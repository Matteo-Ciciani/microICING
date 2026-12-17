#!/usr/bin/env python3
"""
Fraction of each query sequence (genome / contig) covered by matches, computed
from the overlap_clusters.tsv table written by blast_unique_hits.py.

Two ways to define the covered region (--mode):
  spans            (default) the span of each cluster, i.e. min start to max end
                   of the representative and all hits overlapping it
  representatives  only the coordinates of the representative hits

Intervals are merged per query (overlapping or touching intervals count once),
so a base is never counted twice. Coordinates are 1-based inclusive.

Query lengths are taken from the `qlen` column of the cluster table when it is
there (blast_unique_hits.py adds it if the raw BLAST table had qlen), or from
--query-lengths (FASTA, .fai, or two columns `qseqid<TAB>length`; .gz/.bz2/.xz
ok). A lengths file takes precedence and may list queries with no hits, which
then count as 0 covered and enter the total. Query names are always handled as
text, so contig names such as 1, 2, 3 or 007 match between the files.

Lengths are validated: each must be a positive whole number. In a two-column
table only the first line may be a header (its length is not a number); a later
line with a non-numeric length, a duplicate name, or a table without any length
is an error, not silently skipped. Blank lines and lines starting with # are
ignored. FASTA files with duplicate names or empty sequences are rejected.

Output: one row per query (qseqid, qlen, covered_bp, covered_frac, n_regions,
n_clusters) to --out (default stdout); the overall fraction (all queries
pooled) is printed to stderr.

Example
  python genome_coverage.py results/overlap_clusters.tsv --mode spans \\
      --query-lengths genomes.fasta --out coverage.tsv
"""
import argparse
import bz2
import gzip
import lzma
import sys
from itertools import chain

import numpy as np
import pandas as pd

MODE_COLUMNS = {"spans": ("span_start", "span_end"),
                "representatives": ("rep_qstart", "rep_qend")}


def open_text(path):
    """Open a text file, decompressing .gz / .bz2 / .xz by extension."""
    p = str(path)
    if p.endswith(".gz"):
        return gzip.open(p, "rt")
    if p.endswith(".bz2"):
        return bz2.open(p, "rt")
    if p.endswith(".xz"):
        return lzma.open(p, "rt")
    return open(p)


def read_query_lengths(path):
    """
    Return {name: length} from a FASTA, a .fai index or a two-column table
    (.gz/.bz2/.xz ok). Strict: malformed lines, duplicate names, non-positive
    lengths and files without any length raise ValueError.
    """
    lengths = {}
    with open_text(path) as fh:
        # (line number, text) of every non-blank, non-comment line
        lines = ((i, ln) for i, ln in enumerate(fh, 1)
                 if ln.strip() and not ln.lstrip().startswith("#"))
        first = next(lines, None)
        if first is None:
            raise ValueError(f"{path} is empty")
        if first[1].startswith(">"):                    # FASTA
            for i, ln in chain([first], lines):
                if ln.startswith(">"):
                    parts = ln[1:].split()
                    if not parts:
                        raise ValueError(f"{path}, line {i}: FASTA header without a name")
                    name = parts[0]
                    if name in lengths:
                        raise ValueError(f"{path}, line {i}: duplicate sequence name {name!r}")
                    lengths[name] = 0
                else:
                    lengths[name] += len(ln.strip())
            empty = [k for k, v in lengths.items() if v == 0]
            if empty:
                raise ValueError(f"{path}: sequence(s) without bases: {empty[:5]}")
        else:                                           # .fai / two-column table
            for i, ln in chain([first], lines):
                f = ln.rstrip("\r\n").split("\t") if "\t" in ln else ln.split()
                if len(f) < 2:
                    raise ValueError(f"{path}, line {i}: expected 'name<TAB>length', "
                                     f"got {ln.strip()!r}")
                try:
                    n = int(f[1])
                except ValueError:
                    if i == first[0]:                   # only the first line may be a header
                        continue
                    raise ValueError(f"{path}, line {i}: length {f[1]!r} is not an "
                                     "integer (columns swapped or corrupt line?)") from None
                if n < 1:
                    raise ValueError(f"{path}, line {i}: length must be >= 1, got {n}")
                if f[0] in lengths:
                    raise ValueError(f"{path}, line {i}: duplicate name {f[0]!r}")
                lengths[f[0]] = n
    if not lengths:
        raise ValueError(f"{path}: no sequence lengths found (is the first line the "
                         "only one, and is it 'length<TAB>name' instead of 'name<TAB>length'?)")
    return lengths


def _clean_lengths(qlen, source):
    """{str(name): int(length)}; every length must be a positive whole number."""
    out, bad = {}, []
    for k, v in qlen.items():
        try:
            ok = bool(np.isfinite(v)) and float(v) == int(v) and int(v) >= 1
        except (TypeError, ValueError, OverflowError):
            ok = False
        if not ok:
            bad.append((k, v))
        elif str(k) in out:
            raise ValueError(f"{source}: query {str(k)!r} is listed more than once")
        else:
            out[str(k)] = int(v)
    if bad:
        shown = ", ".join(f"{k!r}: {v!r}" for k, v in bad[:5])
        more = f" (and {len(bad) - 5} more)" if len(bad) > 5 else ""
        raise ValueError(f"{source}: query lengths must be positive whole numbers, got {shown}{more}")
    return out


def merge_intervals(df, query_col="qseqid"):
    """
    Merge overlapping or touching [start, end] intervals within each query.
    df needs columns qseqid, start, end (any index). Returns one row per merged
    region. Vectorised: after sorting, a new region starts where an interval
    begins beyond the running maximum end of all previous intervals of that query.
    """
    if df.empty:
        return pd.DataFrame({query_col: pd.Series(dtype=object),
                             "start": pd.Series(dtype="int64"),
                             "end": pd.Series(dtype="int64")})
    d = df.sort_values([query_col, "start", "end"], kind="stable", ignore_index=True)
    run_end = d.groupby(query_col, sort=False)["end"].cummax()
    prev_end = run_end.groupby(d[query_col], sort=False).shift()
    new_region = prev_end.isna() | (d["start"] > prev_end + 1)
    d = d.assign(region=new_region.cumsum())
    return (d.groupby("region", sort=False)
             .agg(**{query_col: (query_col, "first"),
                     "start": ("start", "min"), "end": ("end", "max")})
             .reset_index(drop=True))


def genome_coverage(clusters, mode="spans", qlen=None, query_col="qseqid"):
    """
    clusters : cluster table (overlap_clusters.tsv) as a DataFrame
    mode     : 'spans' or 'representatives'
    qlen     : optional {qseqid: length}; otherwise the table's `qlen` column
    Query names are compared as text. Returns (per_query DataFrame, total dict).
    """
    if mode not in MODE_COLUMNS:
        raise ValueError(f"mode must be one of {sorted(MODE_COLUMNS)}, got {mode!r}")
    scol, ecol = MODE_COLUMNS[mode]
    for c in (query_col, scol, ecol):
        if c not in clusters.columns:
            raise ValueError(f"cluster table has no column {c!r}")
    qid = clusters[query_col].astype(str)               # names are text, even 1, 2, 3

    if qlen is None:
        if "qlen" not in clusters.columns:
            raise ValueError("no query lengths: the cluster table has no `qlen` "
                             "column, so give --query-lengths")
        gap = clusters["qlen"].isna()
        if gap.any():
            raise ValueError("the cluster table has missing qlen values for: "
                             + ", ".join(map(str, qid[gap].unique()[:5])))
        keys = qid.to_numpy()
        per = clusters["qlen"].groupby(keys, sort=False).nunique()
        if (per > 1).any():
            raise ValueError("inconsistent qlen for: " + ", ".join(map(str, per.index[per > 1][:5])))
        qlen = clusters["qlen"].groupby(keys, sort=False).first().to_dict()
        qlen = _clean_lengths(qlen, "the cluster table's qlen column")
    else:
        qlen = _clean_lengths(qlen, "query lengths")
    missing = sorted(set(qid) - set(qlen))
    if missing:
        raise ValueError(f"{len(missing)} queries have no length, e.g. {missing[:5]}")

    covered, n_regions = {}, {}
    if len(clusters):
        if clusters[[scol, ecol]].isna().any().any():
            raise ValueError(f"the cluster table has missing values in {scol}/{ecol}")
        a = pd.to_numeric(clusters[scol]).to_numpy()
        b = pd.to_numeric(clusters[ecol]).to_numpy()
        if not (np.array_equal(a, np.round(a)) and np.array_equal(b, np.round(b))):
            raise ValueError(f"{scol}/{ecol} must be whole numbers")
        start = np.minimum(a, b).astype("int64")
        end = np.maximum(a, b).astype("int64")
        L = qid.map(qlen).to_numpy()
        n_out = int(((start < 1) | (end > L)).sum())
        if n_out:
            print(f"warning: {n_out} interval(s) extend beyond the query; clipped",
                  file=sys.stderr)
        iv = pd.DataFrame({query_col: qid.to_numpy(), "start": np.maximum(start, 1),
                           "end": np.minimum(end, L)})
        iv = iv[iv["start"] <= iv["end"]]
        if len(iv):
            regions = merge_intervals(iv, query_col)
            bp = regions["end"] - regions["start"] + 1
            covered = bp.groupby(regions[query_col]).sum().to_dict()
            n_regions = bp.groupby(regions[query_col]).size().to_dict()
    n_clusters = qid.value_counts().to_dict()

    names = list(qlen)
    per_query = pd.DataFrame({query_col: pd.Series(names, dtype=object),
                              "qlen": pd.Series([qlen[n] for n in names], dtype="int64")})
    for col, mapping in (("covered_bp", covered), ("n_regions", n_regions),
                         ("n_clusters", n_clusters)):
        per_query[col] = per_query[query_col].map(mapping).fillna(0).astype("int64")
    per_query["covered_frac"] = per_query["covered_bp"] / per_query["qlen"]
    per_query = per_query[[query_col, "qlen", "covered_bp", "covered_frac",
                           "n_regions", "n_clusters"]]

    total = {"covered_bp": int(per_query["covered_bp"].sum()),
             "total_bp": int(per_query["qlen"].sum()),
             "n_queries": len(per_query),
             "n_queries_with_hits": int((per_query["covered_bp"] > 0).sum())}
    total["covered_frac"] = (total["covered_bp"] / total["total_bp"]
                             if total["total_bp"] else float("nan"))
    return per_query, total


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("clusters", help="overlap_clusters.tsv from blast_unique_hits.py "
                                    "(.gz/.bz2/.xz allowed)")
    p.add_argument("--mode", choices=sorted(MODE_COLUMNS), default="spans",
                   help="what counts as covered: 'spans' = the min-to-max span of each "
                        "cluster (representative plus the hits overlapping it); "
                        "'representatives' = only the representative hits' own "
                        "coordinates (default: %(default)s)")
    p.add_argument("--query-lengths", metavar="FILE",
                   help="FASTA, .fai or two-column TSV (qseqid, length), .gz/.bz2/.xz ok. "
                        "Needed if the cluster table has no qlen column; overrides it when "
                        "given, and queries listed there with no hits count as 0 covered")
    p.add_argument("--out", metavar="FILE",
                   help="write the per-query table here (default: stdout)")
    a = p.parse_args(argv)

    try:
        # contig names are text (1, 007, NA ...); only empty cells are missing values
        clusters = pd.read_csv(a.clusters, sep="\t", dtype={"qseqid": str},
                               keep_default_na=False, na_values=[""])
        qlen = read_query_lengths(a.query_lengths) if a.query_lengths else None
        per_query, total = genome_coverage(clusters, a.mode, qlen)
    except ValueError as e:
        p.error(str(e))

    per_query.to_csv(a.out or sys.stdout, sep="\t", index=False,
                     float_format="%.6f")
    if total["n_queries"] == 0:
        print(f"[{a.mode}] no queries to report: the cluster table is empty and no "
              "--query-lengths were given", file=sys.stderr)
    else:
        print(f"[{a.mode}] covered {total['covered_bp']:,} of {total['total_bp']:,} bp = "
              f"{total['covered_frac']:.4%} ({total['n_queries_with_hits']} of "
              f"{total['n_queries']} queries have hits)", file=sys.stderr)


if __name__ == "__main__":
    main()
