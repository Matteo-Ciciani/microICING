#!/usr/bin/env python3
"""
Search a genome against the microICING collection and summarise the result.

Runs, in this order:
  1. blastn of the genome against the BLAST database    -> blast_hits.tsv
  2. blast_unique_hits.py on those hits                 -> unique_hits.tsv,
        merged_plasmid_hits.tsv, cluster_members.tsv, overlap_clusters.tsv
  3. genome_coverage.py on the clusters                 -> coverage.tsv

Run it inside the conda environment created by setup.sh (blastn is needed).
The three tools are called exactly as you would call them by hand; the commands
are printed and saved in commands.txt.

Example
  python search_genome.py my_genome.fasta --data-dir /data/microicing \\
      --outdir results --threads 8 --min-pident 95 --min-overlap-frac 0.5

--data-dir is the folder given to setup.sh; it provides the BLAST database
(<data-dir>/blastdb/microICING) and the plasmid ids (<data-dir>/Plasmid_IDs.txt.bz2).
Give --db and/or --plasmids to use other files instead.

All thresholds below are passed on to blast_unique_hits.py only when given, so the
defaults are those of that tool (see blast_unique_hits.py --help).

Anything after a literal "--" is passed to blastn, for example
  python search_genome.py my_genome.fasta --data-dir /data/microicing --outdir results \
      -- -evalue 1e-10 -max_target_seqs 1000
BLAST's own defaults apply otherwise (e.g. -evalue 10, -max_target_seqs 500).
"""
import argparse
import bz2
import gzip
import lzma
import os
import shlex
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
UNIQUE_SCRIPT = HERE / "blast_unique_hits.py"
COVERAGE_SCRIPT = HERE / "genome_coverage.py"

OUTFMT = ("6 qseqid sseqid pident nident qlen slen length mismatch gapopen "
          "qstart qend sstart send sstrand evalue bitscore")
DB_SUBPATH = Path("blastdb") / "microICING"       # as built by setup.sh
PLASMID_FILE = "Plasmid_IDs.txt.bz2"              # as downloaded by setup.sh
DB_EXTENSIONS = (".nin", ".nal", ".ndb")          # any of these marks a nucleotide database
OPENERS = {".gz": gzip.open, ".bz2": bz2.open, ".xz": lzma.open}
RESERVED_BLAST_OPTIONS = {"-query", "-db", "-out", "-outfmt", "-num_threads"}

# options forwarded to blast_unique_hits.py when given: (flag, type, help)
FORWARDED = [
    ("--min-pident", float, "minimum percent identity (values up to 1 are fractions: 0.95 = 95%%)"),
    ("--min-scov", float, "minimum subject coverage after the plasmid merge"),
    ("--min-fragment-frac", float, "early subject-coverage filter / minimum circular fragment, as a fraction of the subject"),
    ("--min-fragment-bp", int, "minimum size in bp of each half of a circular plasmid match"),
    ("--max-gap", int, "tolerance in bp for a circular plasmid junction"),
    ("--max-union-coverage", float, "extra overlap rule: also drop a hit this fraction (0-1] covered by the kept hits together"),
]
OVERLAP = [
    ("--min-overlap-frac", float, "two hits overlap if they share this fraction (0-1] of the shorter one"),
    ("--min-overlap-bp", int, "two hits overlap if they share at least this many bases"),
]


def die(message):
    print(f"ERROR: {message}", file=sys.stderr)
    sys.exit(1)


def opener(path):
    return OPENERS.get(Path(path).suffix, open)


def looks_like_fasta(path):
    with opener(path)(path, "rb") as fh:
        for line in fh:
            if line.strip():
                return line.startswith(b">")
    return False


def database_exists(db):
    return any(Path(str(db) + ext).exists() for ext in DB_EXTENSIONS)


def build_parser():
    p = argparse.ArgumentParser(
        description=__doc__.split("\n\n")[0],
        epilog="Options for blastn can be added after a literal --, e.g.  ... -- -evalue 1e-10 "
               "-max_target_seqs 1000\nBLAST's own defaults apply otherwise (-evalue 10, "
               "-max_target_seqs 500). -query, -db, -out, -outfmt and -num_threads are set by "
               "this script.\nRun with the conda environment of setup.sh activated.",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("genome", help="genome FASTA file (.gz/.bz2/.xz allowed); each sequence is a query")
    p.add_argument("-o", "--outdir", required=True, help="output directory, created if missing; "
                   "files from an earlier run are overwritten")

    src = p.add_argument_group("reference data")
    src.add_argument("--data-dir", metavar="DIR",
                     help="the folder given to setup.sh: provides the BLAST database and the plasmid ids")
    src.add_argument("--db", metavar="PATH",
                     help="BLAST database to search (default: <data-dir>/blastdb/microICING); "
                          "the path must not contain spaces")
    src.add_argument("--plasmids", metavar="FILE",
                     help="file with the plasmid ids, one per line, .gz/.bz2/.xz allowed "
                          "(default: <data-dir>/Plasmid_IDs.txt.bz2)")

    blast = p.add_argument_group("BLAST")
    blast.add_argument("--threads", type=int, default=1, help="blastn threads (default: %(default)s)")
    blast.add_argument("--reuse-blast", action="store_true",
                       help="skip BLAST and use the blast_hits.tsv already in the output directory, "
                            "to try other thresholds quickly (--db and blastn are then not needed)")

    flt = p.add_argument_group("hit filtering and overlap (passed to blast_unique_hits.py)")
    for flag, typ, text in FORWARDED:
        flt.add_argument(flag, type=typ, help=text)
    ovl = flt.add_mutually_exclusive_group()
    for flag, typ, text in OVERLAP:
        ovl.add_argument(flag, type=typ, help=text)

    cov = p.add_argument_group("coverage")
    cov.add_argument("--coverage-mode", choices=["spans", "representatives"], default="spans",
                     help="what counts as covered in coverage.tsv: the span of each cluster, or "
                          "only the representative hits (default: %(default)s)")
    return p


def forwarded_options(args):
    out = []
    for flag, _, _ in FORWARDED + OVERLAP:
        value = getattr(args, flag[2:].replace("-", "_"))
        if value is not None:
            out += [flag, str(value)]
    return out


def unique_command(hits, plasmids, outdir, extra):
    return [sys.executable, str(UNIQUE_SCRIPT), str(hits), "--columns", OUTFMT,
            "--plasmids", str(plasmids), "--outdir", str(outdir), *extra]


def coverage_command(clusters, genome, out, mode):
    return [sys.executable, str(COVERAGE_SCRIPT), str(clusters), "--mode", mode,
            "--query-lengths", str(genome), "--out", str(out)]


def as_text(cmd):
    cmd = ["python" if c == sys.executable else c for c in cmd]
    return shlex.join(cmd)


def check_parameters(plasmids, extra):
    """Run blast_unique_hits.py on an empty file with the given options, so that a bad
    option or value is reported now and not after a long BLAST run."""
    with tempfile.TemporaryDirectory() as tmp:
        empty = Path(tmp) / "no_hits.tsv"
        empty.write_text("")
        proc = subprocess.run(unique_command(empty, plasmids, Path(tmp) / "out", extra),
                              capture_output=True, text=True)
    if proc.returncode != 0:
        die("invalid options for blast_unique_hits.py:\n" + proc.stderr.strip())


def run_blast(cmd, genome):
    """Run blastn; a compressed genome is decompressed on the fly and fed through stdin."""
    if Path(genome).suffix not in OPENERS:
        return subprocess.run(cmd).returncode
    proc = subprocess.Popen(cmd, stdin=subprocess.PIPE)
    try:
        with opener(genome)(genome, "rb") as fh:
            shutil.copyfileobj(fh, proc.stdin, 1 << 20)
        proc.stdin.close()
    except BrokenPipeError:
        pass                                  # blastn stopped reading; its exit code says why
    except (OSError, EOFError, lzma.LZMAError) as e:
        proc.kill()
        proc.wait()
        die(f"could not read {genome}: {e}")
    return proc.wait()


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    blast_extra = []                          # options for blastn: everything after a literal --
    if "--" in argv:
        i = argv.index("--")
        argv, blast_extra = argv[:i], argv[i + 1:]
    p = build_parser()
    a = p.parse_args(argv)
    if a.threads < 1:
        p.error("--threads must be at least 1")

    genome, outdir = Path(a.genome), Path(a.outdir)
    data_dir = Path(a.data_dir) if a.data_dir else None
    db = Path(a.db) if a.db else (data_dir / DB_SUBPATH if data_dir else None)
    plasmids = Path(a.plasmids) if a.plasmids else (data_dir / PLASMID_FILE if data_dir else None)

    # ---- everything that can be checked before the (long) BLAST run
    if not genome.is_file():
        die(f"genome file not found: {genome}")
    if not looks_like_fasta(genome):
        die(f"{genome} does not look like a FASTA file (the first line should start with '>')")
    if plasmids is None:
        die("give --data-dir (the folder used for setup.sh) or --plasmids")
    if not plasmids.is_file():
        die(f"plasmid id file not found: {plasmids}")
    reserved = sorted({t.split("=")[0] for t in blast_extra} & RESERVED_BLAST_OPTIONS)
    if reserved:
        die(f"the blastn options {', '.join(reserved)} are set by this script and must not be given after -- "
            "(use --threads for the number of threads)")
    hits = outdir / "blast_hits.tsv"
    if a.reuse_blast:
        if not hits.is_file():
            die(f"--reuse-blast: {hits} does not exist")
    else:
        if db is None:
            die("give --data-dir (the folder used for setup.sh) or --db")
        if any(c.isspace() for c in str(db)):
            die(f"BLAST cannot use database paths that contain spaces: {db}")
        if not database_exists(db):
            die(f"BLAST database not found: {db} (run setup.sh first, or check --data-dir/--db)")
        if shutil.which("blastn") is None:
            die("blastn not found. Activate the conda environment created by setup.sh "
                "(conda activate microicing).")
    extra = forwarded_options(a)
    check_parameters(plasmids, extra)

    outdir.mkdir(parents=True, exist_ok=True)
    part = outdir / "blast_hits.tsv.part"
    blast_cmd = ["blastn", "-query", "-" if genome.suffix in OPENERS else str(genome.resolve()),
                 "-db", str(Path(db).resolve()) if db else "", "-out", str(part),
                 "-outfmt", OUTFMT, "-num_threads", str(a.threads), *blast_extra]
    unique_cmd = unique_command(hits.resolve(), plasmids.resolve(), outdir.resolve(), extra)
    coverage_cmd = coverage_command(outdir.resolve() / "overlap_clusters.tsv", genome.resolve(),
                                    outdir.resolve() / "coverage.tsv", a.coverage_mode)

    blast_text = as_text(blast_cmd).replace(str(part), str(hits.resolve()))
    if genome.suffix in OPENERS:
        tool = {".gz": "gzip -dc", ".bz2": "bzip2 -dc", ".xz": "xz -dc"}[genome.suffix]
        blast_text = f"{tool} {shlex.quote(str(genome.resolve()))} | {blast_text}"
    lines = [] if a.reuse_blast else [blast_text]
    (outdir / "commands.txt").write_text(
        "\n".join(["# commands run by search_genome.py"] + (["# BLAST skipped (--reuse-blast)"] if a.reuse_blast else [])
                  + lines + [as_text(unique_cmd), as_text(coverage_cmd)]) + "\n")

    # ---- 1. BLAST
    if a.reuse_blast:
        print(f"\n==> [1/3] BLAST skipped, using {hits}", file=sys.stderr)
    else:
        print(f"\n==> [1/3] BLAST: {genome} against {db}", file=sys.stderr)
        part.unlink(missing_ok=True)
        code = run_blast(blast_cmd, genome)
        if code != 0:
            part.unlink(missing_ok=True)
            die(f"blastn failed (exit code {code})")
        os.replace(part, hits)

    # ---- 2. unique hits
    print("\n==> [2/3] Non-overlapping hits (blast_unique_hits.py)", file=sys.stderr)
    code = subprocess.run(unique_cmd).returncode
    if code != 0:
        die(f"blast_unique_hits.py failed (exit code {code})")

    # ---- 3. coverage
    print("\n==> [3/3] Genome coverage (genome_coverage.py)", file=sys.stderr)
    code = subprocess.run(coverage_cmd).returncode
    if code != 0:
        die(f"genome_coverage.py failed (exit code {code})")

    print(f"\nDone. Results are in {outdir}/\n"
          "  blast_hits.tsv           raw BLAST output\n"
          "  unique_hits.tsv          the non-overlapping hits (main result)\n"
          "  merged_plasmid_hits.tsv  hits merged into circular plasmid matches\n"
          "  cluster_members.tsv      hits removed because they overlap a kept hit\n"
          "  overlap_clusters.tsv     one row per kept hit with its overlapping hits\n"
          "  coverage.tsv             fraction of each genome sequence covered\n"
          "  commands.txt             the commands that were run", file=sys.stderr)


if __name__ == "__main__":
    main()
