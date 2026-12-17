#!/usr/bin/env python3
"""
Reduce BLAST hits of query sequences (genomes/contigs) against subject sequences
(ICs) to a set of (almost) non-overlapping hits on the query.

Pipeline
  0. read the raw table(s) in chunks; per chunk keep only hits with
     pident >= min_pident and subject coverage >= min_fragment_frac
     (everything else is discarded and never stored)
  1. merge circularly permuted plasmid hits (hit A ends at the subject end,
     hit B starts at the subject start, adjacent on the query)
  2. subject-coverage filter (scov >= min_scov), computed after the merge
  3. overlap analysis on ALL remaining hits: in priority order (bitscore, then
     alignment length, then pident, then sseqid) a hit is kept as a
     representative unless it conflicts (overlaps on the query by at least the
     threshold) with an already kept hit. The representatives form a maximal
     independent set of the overlap graph.
  4. every hit removed in step 3 (a "member") is assigned to the representative
     it overlaps most and annotated with how it relates to that representative:
       nested     lies completely inside the representative
       identical  has exactly the representative's query interval
       contains   completely contains the representative (the representative
                  outranks it) and is not nested in any representative
       partial    overlaps the representative without either containing the other
     Nesting is deliberately judged only against the final representatives: a
     hit inside a hit that itself lost is NOT removed, it competes on its own.

Outputs (TSV, written to --outdir)
  unique_hits.tsv          representatives = main table of non-overlapping hits
  merged_plasmid_hits.tsv  original hits that were merged into circular hits
  cluster_members.tsv      hits removed in the overlap step, with cluster_id,
                           representative, overlap_type (see above), nested_in
                           and also_overlaps (the other representatives it touches
                           in any way, also ones it contains)
  overlap_clusters.tsv     one row per representative with its member hits and
                           the cluster span (min/max query coordinate)

Example
  python blast_unique_hits.py hits_*.tsv.gz --plasmids plasmid_ids.txt \\
      --outdir results --min-pident 95 --min-scov 0.8 --min-overlap-frac 0.3

Input: tab-separated, 1-based inclusive coordinates. Required columns: qseqid,
sseqid, pident, length, mismatch, gapopen, qstart, qend, sstart, send, slen,
evalue, bitscore, sstrand ('plus'/'minus'); nident and qlen are used if present.
  * with a header line, all required columns must be in it; a leading unnamed
    index column is used as hit id and must hold integers (otherwise hits are
    numbered 1.. in input order);
  * raw BLAST output without a header (-outfmt 6) needs --columns, the column
    names in file order, e.g. --columns "qseqid sseqid pident nident qlen slen
    length mismatch gapopen qstart qend sstart send sstrand evalue bitscore".
The `scov` column is always recomputed as (|send - sstart| + 1) / slen.
Merged circular hits get synthetic subject coordinates with sstart < send even
on the minus strand; their strand is stored in `sstrand`, never re-inferred
from the coordinates.
"""
import argparse
import bz2
import gzip
import lzma
import os
import re
import sys
import warnings
from collections import namedtuple

import numpy as np
import pandas as pd

PipelineResult = namedtuple(
    "PipelineResult", ["unique", "merged_plasmid_hits", "members", "clusters", "stats"])
CircularMerge = namedtuple("CircularMerge", ["table", "merged_hits"])
UniqueHits = namedtuple("UniqueHits", ["hits", "clusters"])

REQUIRED_COLUMNS = ["qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
                    "qstart", "qend", "sstart", "send", "slen", "evalue",
                    "bitscore", "sstrand"]
OPTIONAL_COLUMNS = ["nident", "qlen"]            # used when present
STD_COLUMNS = ["qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
               "qstart", "qend", "sstart", "send", "evalue", "bitscore"]  # BLAST 'std'
NUMERIC_COLUMNS = ["pident", "length", "qstart", "qend", "sstart", "send",
                   "slen", "evalue", "bitscore"]
DEFAULT_PRIORITY = ("bitscore", "length", "pident")


# =============================================================================
# 0. reading + early filtering
# =============================================================================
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


def read_plasmid_ids(path):
    """One sseqid per line; blank lines and lines starting with '#' are ignored."""
    with open_text(path) as fh:
        lines = (ln.strip() for ln in fh)
        return {ln for ln in lines if ln and not ln.startswith("#")}


def parse_columns(spec):
    """
    Turn a column specification into a list of names. Accepts a list, or a string
    separated by spaces and/or commas, as given to BLAST's -outfmt: an optional
    leading '6' is ignored and the token 'std' expands to the 12 standard fields.
    """
    if not isinstance(spec, str):
        names = list(spec)
    else:
        tokens = [t for t in re.split(r"[\s,]+", spec.strip()) if t]
        if tokens and tokens[0].isdigit():
            if tokens[0] != "6":
                raise ValueError(f"--columns: only tabular format 6 is supported, got {tokens[0]!r}")
            tokens = tokens[1:]
        names = []
        for t in tokens:
            names += STD_COLUMNS if t == "std" else [t]
    dup = sorted({c for c in names if names.count(c) > 1})
    if dup:
        raise ValueError(f"column names given more than once: {dup}")
    missing = [c for c in REQUIRED_COLUMNS if c not in names]
    if missing:
        raise ValueError(f"the column specification lacks required columns {missing}; "
                         f"required: {REQUIRED_COLUMNS}")
    return names


def normalize_min_pident(x):
    """Thresholds <= 1 are read as fractions: 0.8 means 80 (percent identity)."""
    return 100 * x if x <= 1 else x


def read_filtered_hits(paths, min_pident, min_fragment_frac, chunksize=1_000_000,
                       sep="\t", log=None, columns=None):
    """
    Read one or more BLAST tables in chunks. Each chunk gets
    scov = (|send - sstart| + 1) / slen (overwriting any input scov column) and
    only hits with pident >= min_pident and scov >= min_fragment_frac are kept.
    Filtered-out hits are not stored. Returns (table, n_read). Files with a header
    but no hits are fine; a 0-byte file is skipped with a warning (it is what BLAST
    writes when nothing matched). Hit ids from a leading unnamed column must be
    integers.

    columns : None if every file has a header line containing all of
        REQUIRED_COLUMNS (a leading unnamed index column is used as hit id).
        Otherwise the column names of the header-less files in file order (a
        list, or a string such as "6 std qlen slen sstrand"); the files are then
        read without a header and hits are numbered 1.. in input order.
    """
    if isinstance(paths, (str, os.PathLike)):
        paths = [paths]
    min_pident = normalize_min_pident(min_pident)
    names = parse_columns(columns) if columns is not None else None

    kept, n_read, offset = [], 0, 1
    all_cols = list(names) if names is not None else None      # schema if no file has rows
    for path in paths:
        try:                                            # probe the first line
            if names is None:
                header = pd.read_csv(path, sep=sep, nrows=0).columns
            else:
                n_fields = pd.read_csv(path, sep=sep, header=None, nrows=1).shape[1]
        except pd.errors.EmptyDataError:                # 0-byte file, e.g. BLAST found no hits
            warnings.warn(f"{path} is empty (0 bytes); treated as 0 hits")
            continue
        if names is None:                               # file must have a header
            missing = [c for c in REQUIRED_COLUMNS if c not in header]
            if missing:
                raise ValueError(
                    f"{path}: the header line lacks required columns {missing}. "
                    "For raw BLAST output without a header, give the column names "
                    "in file order with --columns (e.g. --columns \"qseqid sseqid "
                    "pident length mismatch gapopen qstart qend sstart send evalue "
                    "bitscore slen sstrand\").")
            has_index = str(header[0]).startswith("Unnamed")
            kwargs = dict(index_col=0 if has_index else None)
        else:                                           # header-less, explicit names
            if n_fields != len(names):
                raise ValueError(f"{path}: the file has {n_fields} columns but "
                                 f"--columns names {len(names)}")
            has_index = False
            kwargs = dict(header=None, names=names, index_col=False)

        for chunk in pd.read_csv(path, sep=sep, chunksize=chunksize, **kwargs):
            if chunk.empty:                             # header-only file: nothing to check or keep
                all_cols = list(chunk.columns)
                continue
            bad = [c for c in NUMERIC_COLUMNS if not pd.api.types.is_numeric_dtype(chunk[c])]
            if bad:
                raise ValueError(
                    f"{path}: column(s) {bad} are not numeric. With --columns the "
                    "file must not have a header line, and the names must be in "
                    "file order; without --columns it must have a proper header.")
            wrong = ~chunk["sstrand"].isin(("plus", "minus"))
            if wrong.any():
                raise ValueError(f"{path}: sstrand must be 'plus' or 'minus', found "
                                 f"{sorted(chunk.loc[wrong, 'sstrand'].astype(str).unique())[:5]}; "
                                 "check the column order")
            if has_index and not pd.api.types.is_integer_dtype(chunk.index):
                raise ValueError(f"{path}: the leading unnamed column is used as hit id and "
                                 "must contain integers (merged hits get new integer ids)")
            if not has_index:
                chunk.index = np.arange(offset, offset + len(chunk))
            all_cols = list(chunk.columns)
            offset += len(chunk)
            n_read += len(chunk)
            # scov is computed once here: used for the early filter and kept
            chunk["scov"] = ((chunk["send"] - chunk["sstart"]).abs() + 1) / chunk["slen"]
            keep = (chunk["pident"] >= min_pident) & (chunk["scov"] >= min_fragment_frac)
            if keep.any():
                kept.append(chunk[keep])
            if log:
                log(f"  {path}: {n_read:,} hits read, {sum(map(len, kept)):,} kept")
    if kept:
        table = pd.concat(kept)
    else:
        cols = list(all_cols or REQUIRED_COLUMNS)
        if "scov" not in cols:                          # the input may already have one
            cols.append("scov")
        table = pd.DataFrame(columns=cols)
    table.index.name = None
    if not table.index.is_unique:
        raise ValueError("hit ids (index column) are not unique across the input files")
    return table, n_read


# =============================================================================
# 1. circularly permuted plasmid hits
# =============================================================================
def merge_circular_hits(df, plasmid_ids, max_gap=100,
                        min_fragment_bp=100, min_fragment_frac=0.05, sep=","):
    """
    Merge circularly permuted plasmid hits. If a plasmid reference (subject) is
    assembled with a different origin, BLAST splits the match in two hits that
    cross the subject origin:
        hit A: query q1..m  <-> subject k+1..slen   (ends at the subject end)
        hit B: query m+1..n <-> subject 1..k        (starts at the subject start)

    max_gap : bp tolerance for (a) gap/overlap between A and B on the query and
        (b) distance of A's end from the subject end / B's start from the
        subject start.
    min_fragment_bp, min_fragment_frac : each fragment must contribute at least
        max(min_fragment_bp, min_fragment_frac * slen) subject bp that the other
        fragment does not cover.

    Per (qseqid, sseqid), plus and minus strand are evaluated separately
    (minus-strand subject coordinates are flipped, s' = slen + 1 - s) and the
    best pair, i.e. the largest union of subject coverage, is merged (ties:
    summed bitscore, smaller gap, earlier query position). One pair per
    (qseqid, sseqid): extra copies stay as ordinary hits.

    Merged hit: qstart/qend = min/max; length = qend - qstart + 1 (inclusive
    query span, including any gap between the two hits); sstart = lowest subject
    position (strand-flipped frame for minus), send = sstart + union - 1
    (synthetic, sstart < send also for minus hits, which keep sstrand == 'minus';
    reflects the UNION of subject coverage); pident = mean weighted by alignment
    length; nident/mismatch/gapopen/bitscore summed; evalue = min; scov
    recomputed; `merged` = True; `merged_from` = "idxA,idxB". New hits get
    integer index max(index)+1, ...

    Returns CircularMerge(table, merged_hits); merged_hits are the removed
    original hits with a `merged_into` column.
    """
    if len(df) and not pd.api.types.is_integer_dtype(df.index):
        raise ValueError("hit ids (the index) must be integers: merged hits get new "
                         "integer ids max(index)+1, ...")
    plasmid_ids = set(plasmid_ids)
    out = df.copy()
    out["merged"] = False
    out["merged_from"] = ""
    empty = df.iloc[0:0].assign(merged_into=pd.Series(dtype="int64"))

    sub = df[df["sseqid"].isin(plasmid_ids)]
    if len(sub) < 2:
        return CircularMerge(out, empty)

    slen = sub["slen"].to_numpy()
    qlo = np.minimum(sub["qstart"], sub["qend"]).to_numpy()
    qhi = np.maximum(sub["qstart"], sub["qend"]).to_numpy()
    slo = np.minimum(sub["sstart"], sub["send"]).to_numpy()
    shi = np.maximum(sub["sstart"], sub["send"]).to_numpy()
    minus = (sub["sstrand"] == "minus").to_numpy()
    lo = np.where(minus, slen + 1 - shi, slo)          # plus-strand frame
    hi = np.where(minus, slen + 1 - slo, shi)
    is_a = (slen - hi) <= max_gap                      # ends at the subject end
    is_b = (lo - 1) <= max_gap                         # starts at the subject start
    minfrag = np.maximum(min_fragment_bp, min_fragment_frac * slen)

    cand = pd.DataFrame({"q": sub["qseqid"].to_numpy(), "s": sub["sseqid"].to_numpy(),
                         "minus": minus, "pos": np.arange(len(sub)),
                         "is_a": is_a, "is_b": is_b})
    cand = cand[cand.is_a | cand.is_b]
    bits = sub["bitscore"].to_numpy()

    chosen = []                                        # (posA, posB, is_minus, union)
    for _, g in cand.groupby(["q", "s"], sort=False):
        best = None
        for strand, gs in g.groupby("minus"):
            A = gs.pos[gs.is_a].to_numpy()
            B = gs.pos[gs.is_b].to_numpy()
            if len(A) == 0 or len(B) == 0:
                continue
            a, b = A[:, None], B[None, :]
            gap = qlo[b] - qhi[a] - 1                  # < 0: overlap on the query
            ov = np.maximum(0, np.minimum(hi[a], hi[b]) - np.maximum(lo[a], lo[b]) + 1)
            la, lb = hi[a] - lo[a] + 1, hi[b] - lo[b] + 1
            mf = minfrag[a]
            ok = ((a != b) & (np.abs(gap) <= max_gap)
                  & (qlo[b] > qlo[a]) & (qhi[b] > qhi[a])
                  & (la - ov >= mf) & (lb - ov >= mf))
            if not ok.any():
                continue
            ia, ib = np.nonzero(ok)
            union = (la + lb - ov)[ia, ib]
            bs = bits[A[ia]] + bits[B[ib]]
            ag = np.abs(gap[ia, ib])
            k = np.lexsort((qlo[A[ia]], ag, -bs, -union))[0]
            cand_best = (union[k], bs[k], A[ia[k]], B[ib[k]], bool(strand))
            if best is None or cand_best[:2] > best[:2]:
                best = cand_best
        if best is not None:
            chosen.append((best[2], best[3], best[4], best[0]))

    if not chosen:
        return CircularMerge(out, empty)

    idx = sub.index.to_numpy()
    next_id = int(df.index.max()) + 1
    new_rows, removed = [], []
    for n_i, (pa, pb, is_minus, union) in enumerate(chosen):
        ra, rb = sub.iloc[pa], sub.iloc[pb]
        new_id = next_id + n_i
        row = ra.copy()                                # other columns from hit A
        qs, qe = min(qlo[pa], qlo[pb]), max(qhi[pa], qhi[pb])
        sst = int(min(lo[pa], lo[pb]))
        wa, wb = ra["length"], rb["length"]
        row["qstart"], row["qend"] = qs, qe
        row["length"] = qe - qs + 1
        row["sstart"], row["send"] = sst, sst + int(union) - 1
        row["sstrand"] = "minus" if is_minus else "plus"
        row["pident"] = (ra["pident"] * wa + rb["pident"] * wb) / (wa + wb)
        for c in ("nident", "mismatch", "gapopen"):
            if c in row.index:
                row[c] = ra[c] + rb[c]
        row["bitscore"] = ra["bitscore"] + rb["bitscore"]
        row["evalue"] = min(ra["evalue"], rb["evalue"])
        if "scov" in row.index:
            row["scov"] = (row["send"] - row["sstart"] + 1) / row["slen"]
        row["merged"] = True
        row["merged_from"] = sep.join(str(x) for x in (idx[pa], idx[pb]))
        row.name = new_id
        new_rows.append(row)
        removed += [(idx[pa], new_id), (idx[pb], new_id)]

    gone = [r[0] for r in removed]
    merged_hits = df.loc[gone].copy()
    merged_hits["merged_into"] = [r[1] for r in removed]

    new_df = pd.DataFrame(new_rows)
    for c in out.columns:                              # keep original dtypes
        try:
            new_df[c] = new_df[c].astype(out[c].dtype)
        except (ValueError, TypeError):
            pass
    table = pd.concat([out.drop(index=gone), new_df[out.columns]])
    return CircularMerge(table, merged_hits)


# =============================================================================
# 2. overlap analysis (priority-ordered maximal independent set) + annotation
# =============================================================================
_MIN_BIN = 1000    # smallest grid cell (bp)
_MAX_CELLS = 64    # a hit spanning more grid cells than this is kept in a short side list


def _grid_register(bins, big, p, s, e, bin_size):
    """Index hit p (interval s..e) in the grid, or in `big` if it spans too many cells."""
    c0, c1 = s // bin_size, e // bin_size
    if c1 - c0 >= _MAX_CELLS:
        big.append(p)
    else:
        for c in range(c0, c1 + 1):
            bins.setdefault(c, []).append(p)


def _grid_neighbours(bins, big, s, e, bin_size):
    """
    Yield every registered hit that shares a grid cell with s..e (each once),
    plus all `big` hits. A superset of the hits that overlap s..e; the caller
    computes the exact overlap. The cost is bounded by min(cells spanned by s..e,
    non-empty cells), so one huge hit among many tiny ones cannot slow things down.
    """
    yield from big
    c0, c1 = s // bin_size, e // bin_size
    cells = range(c0, c1 + 1) if c1 - c0 < len(bins) else [c for c in bins if c0 <= c <= c1]
    seen = set()
    for c in cells:
        for j in bins.get(c, ()):
            if j not in seen:
                seen.add(j)
                yield j


def _relation(sp, ep, sj, ej):
    """How hit p (sp..ep) relates to representative j (sj..ej) on the query."""
    if sj <= sp and ep <= ej:
        return "identical" if (sj == sp and ej == ep) else "nested"
    if sp <= sj and ej <= ep:
        return "contains"
    return "partial"


def _validate_overlap_params(min_overlap_bp, min_overlap_frac, max_union_coverage):
    if (min_overlap_bp is None) == (min_overlap_frac is None):
        raise ValueError("give exactly one of min_overlap_bp, min_overlap_frac")
    if min_overlap_bp is not None and not min_overlap_bp >= 1:
        raise ValueError("min_overlap_bp must be >= 1")
    if min_overlap_frac is not None and not 0 < min_overlap_frac <= 1:
        raise ValueError("min_overlap_frac must be in (0, 1]")
    if max_union_coverage is not None and not 0 < max_union_coverage <= 1:
        raise ValueError("max_union_coverage must be in (0, 1]")


def select_unique_hits(df, min_overlap_bp=None, min_overlap_frac=None,
                       max_union_coverage=None, priority_cols=DEFAULT_PRIORITY,
                       query_col="qseqid", subject_col="sseqid",
                       qstart_col="qstart", qend_col="qend", sep=","):
    """
    Overlap analysis on ALL hits of df (no nested pre-filter).

    Hits are processed per query in priority order (priority_cols descending,
    then sseqid ascending, then row order; default bitscore > length > pident).
    A hit becomes a representative unless it conflicts with an already selected
    representative; the representatives are therefore a maximal independent set
    of the overlap graph. Two hits conflict if their query overlap (inclusive)
    is >= min_overlap_bp, or >= min_overlap_frac * (query span of the shorter
    hit); give exactly one. With min_overlap_bp the threshold is capped at the
    shorter hit's span. A hit completely inside another one always conflicts
    with it, but only if that other hit is selected: a hit nested in a hit that
    lost to a third one survives when it does not conflict with anything kept.
    max_union_coverage (None = off): a hit that conflicts with no single
    representative but is covered >= this fraction by the union of the
    representatives also becomes a member (assign_reason 'union_coverage').

    Every other hit is a member of the representative it overlaps most (ties:
    higher priority) and gets
      overlap_type  nested | identical | contains | partial, relative to that
                    representative (see the module docstring)
      nested_in     sseqids of all representatives that completely contain it
                    (identical intervals excluded)
      also_overlaps sseqids of the other representatives it overlaps in any way,
                    including ones it completely contains; unlike overlap_type
                    (which only describes the assigned representative)

    Returns UniqueHits(hits, clusters): `hits` is df plus the columns role,
    cluster_id, representative, representative_idx, overlap_with_rep,
    overlap_type, nested_in, also_overlaps, assign_reason; `clusters` has one
    row per representative.
    """
    _validate_overlap_params(min_overlap_bp, min_overlap_frac, max_union_coverage)
    use_bp = min_overlap_bp is not None
    thr = min_overlap_bp if use_bp else min_overlap_frac
    use_union = max_union_coverage is not None
    for c in priority_cols:
        if c not in df.columns:
            raise ValueError(f"priority column {c!r} is not in the table")
    n = len(df)

    new_cols = ["role", "cluster_id", "representative", "representative_idx",
                "overlap_with_rep", "overlap_type", "nested_in", "also_overlaps",
                "assign_reason"]
    cl_cols = ["cluster_id", query_col, "representative", "representative_idx",
               "rep_qstart", "rep_qend", "span_start", "span_end",
               "n_members", "n_nested", "members", "member_idx"]
    has_qlen = "qlen" in df.columns
    if has_qlen:
        cl_cols.insert(2, "qlen")
    if n == 0:
        return UniqueHits(df.assign(**{c: [] for c in new_cols}),
                          pd.DataFrame(columns=cl_cols))

    q = pd.factorize(df[query_col])[0]
    a, b = df[qstart_col].to_numpy(), df[qend_col].to_numpy()
    s, e = np.minimum(a, b), np.maximum(a, b)
    span = e - s + 1                                   # query span of each hit
    subj = df[subject_col].to_numpy(dtype=object)

    # priority order: query, then priority_cols (each descending, first = most
    # important), then sseqid ascending, then row position. np.lexsort sorts by
    # its LAST key first, hence the reversed construction.
    keys = [np.arange(n), pd.factorize(subj, sort=True)[0]]
    keys += [-df[c].to_numpy() for c in reversed(priority_cols)]
    keys += [q]
    order = np.lexsort(keys)
    rank = np.empty(n, dtype=np.int64)                 # smaller = higher priority
    rank[order] = np.arange(n)

    qo = q[order]
    bstart = np.flatnonzero(np.r_[True, qo[1:] != qo[:-1]]).tolist()
    bstop = bstart[1:] + [n]

    s_l, e_l, span_l, rank_l = s.tolist(), e.tolist(), span.tolist(), rank.tolist()
    order_l = order.tolist()
    BIN = max(_MIN_BIN, int(np.percentile(span, 75)))  # grid cell size

    def conflict(ov, li, lj):
        m = li if li < lj else lj
        return ov >= (min(thr, m) if use_bp else thr * m)

    is_rep = np.zeros(n, dtype=bool)
    assigned = np.full(n, -1, dtype=np.int64)          # representative of each hit
    ov_rep = np.zeros(n, dtype=np.int64)
    reason = [""] * n
    otype = [""] * n
    nested_in = [""] * n
    also = [""] * n

    for st, sp in zip(bstart, bstop):
        block = order_l[st:sp]
        bins, big = {}, []
        rejected = []

        for p in block:                                # ---- greedy selection
            sp_, ep_, lp = s_l[p], e_l[p], span_l[p]
            near, why = [], 0
            for j in _grid_neighbours(bins, big, sp_, ep_, BIN):
                ov = min(ep_, e_l[j]) - max(sp_, s_l[j]) + 1
                if ov < 1:
                    continue
                if conflict(ov, lp, span_l[j]):
                    why = 1
                    break
                near.append(j)
            if not why and use_union and near:
                iv = sorted((max(sp_, s_l[j]), min(ep_, e_l[j])) for j in near)
                cov, cs, ce = 0, iv[0][0], iv[0][1]
                for x, y in iv[1:]:
                    if x > ce + 1:
                        cov += ce - cs + 1
                        cs, ce = x, y
                    else:
                        ce = max(ce, y)
                cov += ce - cs + 1
                if cov >= max_union_coverage * lp:
                    why = 2
            if why:
                reason[p] = "overlap" if why == 1 else "union_coverage"
                rejected.append(p)
            else:
                is_rep[p] = True
                assigned[p] = p
                _grid_register(bins, big, p, sp_, ep_, BIN)

        for p in rejected:                             # ---- assign + annotate members
            sp_, ep_, lp = s_l[p], e_l[p], span_l[p]
            cand = []                                  # (overlap, rep, conflicts)
            for j in _grid_neighbours(bins, big, sp_, ep_, BIN):
                ov = min(ep_, e_l[j]) - max(sp_, s_l[j]) + 1
                if ov >= 1:
                    cand.append((ov, j, conflict(ov, lp, span_l[j])))
            pool = [c for c in cand if c[2]] or cand
            ov_best, j_best, _ = max(pool, key=lambda c: (c[0], -rank_l[c[1]]))
            assigned[p], ov_rep[p] = j_best, ov_best
            otype[p] = _relation(sp_, ep_, s_l[j_best], e_l[j_best])
            inside = sorted((j for _, j, _ in cand
                             if _relation(sp_, ep_, s_l[j], e_l[j]) == "nested"),
                            key=rank_l.__getitem__)
            nested_in[p] = sep.join(dict.fromkeys(subj[j] for j in inside))
            others = sorted((j for _, j, _ in cand if j != j_best),
                            key=rank_l.__getitem__)
            also[p] = sep.join(dict.fromkeys(subj[j] for j in others))

    # ---- cluster ids (ordered by query appearance, then start) and tables
    reps = np.flatnonzero(is_rep)
    reps = reps[np.lexsort((rank[reps], e[reps], s[reps], q[reps]))]
    cid = np.zeros(n, dtype=np.int64)
    cid[reps] = np.arange(1, len(reps) + 1)
    cluster_of = cid[assigned]

    members = {r: [] for r in reps.tolist()}
    for p in np.flatnonzero(~is_rep).tolist():
        members[int(assigned[p])].append(p)

    idx = df.index.to_numpy()
    rows = []
    for r in reps.tolist():
        m = members[r]
        row = {
            "cluster_id": int(cid[r]), query_col: df[query_col].iat[r],
            "representative": subj[r], "representative_idx": idx[r],
            "rep_qstart": s_l[r], "rep_qend": e_l[r],
            "span_start": min([s_l[r]] + [s_l[x] for x in m]),
            "span_end": max([e_l[r]] + [e_l[x] for x in m]),
            "n_members": len(m),
            "n_nested": sum(otype[x] == "nested" for x in m),
            "members": sep.join(dict.fromkeys(subj[x] for x in m)),
            "member_idx": sep.join(str(idx[x]) for x in m),
        }
        if has_qlen:
            row["qlen"] = df["qlen"].iat[r]
        rows.append(row)
    clusters = pd.DataFrame(rows, columns=cl_cols)

    hits = df.copy()
    hits["role"] = np.where(is_rep, "representative", "member")
    hits["cluster_id"] = cluster_of
    hits["representative"] = subj[assigned]
    hits["representative_idx"] = idx[assigned]
    hits["overlap_with_rep"] = ov_rep
    hits["overlap_type"] = otype
    hits["nested_in"] = nested_in
    hits["also_overlaps"] = also
    hits["assign_reason"] = reason
    return UniqueHits(hits, clusters)


# =============================================================================
# pipeline + CLI
# =============================================================================
ANNOTATION_COLUMNS = ["role", "representative", "representative_idx",
                      "overlap_with_rep", "overlap_type", "nested_in",
                      "also_overlaps", "assign_reason"]


def run_pipeline(inputs, plasmid_ids, min_pident=0.8, min_scov=0.8,
                 min_fragment_frac=0.10, min_fragment_bp=200, max_gap=200,
                 min_overlap_bp=None, min_overlap_frac=None,
                 max_union_coverage=None, chunksize=1_000_000, sep="\t",
                 log=None, columns=None):
    """Run the whole pipeline; returns PipelineResult (see module docstring)."""
    log = log or (lambda *_: None)
    if min_overlap_bp is None and min_overlap_frac is None:
        min_overlap_frac = 0.5
    _validate_overlap_params(min_overlap_bp, min_overlap_frac, max_union_coverage)  # fail fast
    if min_fragment_frac > min_scov:
        raise ValueError("min_fragment_frac must be <= min_scov: the early filter "
                         "would otherwise discard hits that pass the scov filter")
    stats = {}

    log(f"reading + early filtering (pident >= {normalize_min_pident(min_pident):g}, "
        f"subject coverage >= {min_fragment_frac:g})")
    table, stats["hits_read"] = read_filtered_hits(
        inputs, min_pident, min_fragment_frac, chunksize, sep, log=None,
        columns=columns)
    stats["after_early_filter"] = len(table)
    log(f"  {stats['hits_read']:,} hits read, {len(table):,} kept")

    log("merging circularly permuted plasmid hits")
    circ = merge_circular_hits(table, plasmid_ids, max_gap=max_gap,
                               min_fragment_bp=min_fragment_bp,
                               min_fragment_frac=min_fragment_frac)
    table = circ.table
    stats["circular_merged"] = int(table["merged"].sum())

    table = table[table["scov"] >= min_scov]
    stats["after_scov_filter"] = len(table)
    log(f"  {stats['circular_merged']} merged hits; {len(table):,} hits pass scov >= {min_scov}")

    # report originals only for merged hits that survived the scov filter
    mh = circ.merged_hits
    mh = mh[mh["merged_into"].isin(table.index)]

    log("overlap analysis")
    res = select_unique_hits(table, min_overlap_bp=min_overlap_bp,
                             min_overlap_frac=min_overlap_frac,
                             max_union_coverage=max_union_coverage)
    hits = res.hits
    member_rows = hits[hits["role"] == "member"].drop(columns=["role"])
    stats["clusters"] = len(res.clusters)
    stats["cluster_members"] = len(member_rows)
    stats["overlap_types"] = member_rows["overlap_type"].value_counts().to_dict()
    log(f"  {stats['clusters']:,} non-overlapping hits; {len(member_rows):,} removed "
        f"hits {stats['overlap_types']}")

    reps = hits[hits["role"] == "representative"].drop(columns=ANNOTATION_COLUMNS)
    cl = res.clusters.set_index("cluster_id")
    reps["n_overlapping"] = reps["cluster_id"].map(cl["n_members"]).astype(int)
    reps["n_nested"] = reps["cluster_id"].map(cl["n_nested"]).astype(int)
    return PipelineResult(reps, mh, member_rows, res.clusters, stats)


def main(argv=None):
    p = argparse.ArgumentParser(
        description=__doc__.split("\n\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter)

    io = p.add_argument_group("input / output")
    io.add_argument("inputs", nargs="+",
                    help="raw BLAST table(s), tab-separated, .gz/.bz2/.xz allowed. With a "
                         "header line it must contain all required columns (qseqid, sseqid, "
                         "pident, length, mismatch, gapopen, qstart, qend, sstart, send, "
                         "slen, evalue, bitscore, sstrand; nident and qlen are used if "
                         "present) and a leading unnamed index column is used as hit id. "
                         "Files without a header need --columns")
    io.add_argument("--columns", metavar="STRING",
                    help="column names, in file order, of header-less input files, e.g. "
                         "\"qseqid sseqid pident nident qlen slen length mismatch gapopen "
                         "qstart qend sstart send sstrand evalue bitscore\". Separated by "
                         "spaces or commas; as in BLAST's -outfmt, a leading 6 is ignored "
                         "and 'std' stands for the 12 standard fields. Must include all "
                         "required columns. Do not use it for files that have a header "
                         "line; hits are then numbered 1.. in input order")
    io.add_argument("--plasmids", required=True, metavar="FILE",
                    help="text file with the plasmid sseqids, one per line (.gz/.bz2/.xz "
                         "allowed; blank lines and lines starting with # are ignored); "
                         "only these subjects are tested for circular permutation")
    io.add_argument("--outdir", default=".",
                    help="directory for the four output TSV files, created if missing "
                         "(default: %(default)s)")
    io.add_argument("--prefix", default="",
                    help="text prepended to the output file names (default: none)")
    io.add_argument("--chunksize", type=int, default=1_000_000,
                    help="rows read per chunk; hits failing the early filters are "
                         "discarded chunk by chunk "
                         "(default: %(default)s)")
    io.add_argument("--sep", default="\t",
                    help="column separator of the input files (default: tab)")

    flt = p.add_argument_group("filters")
    flt.add_argument("--min-pident", type=float, default=0.80,
                     help="discard hits with percent identity below this value, applied "
                          "while reading, before any merging. Values <= 1 are read as "
                          "fractions (0.8 = 80%%), larger values as percent "
                          "(default: %(default)s)")
    flt.add_argument("--min-scov", type=float, default=0.80,
                     help="minimum subject coverage, (|send-sstart|+1)/slen, applied after "
                          "the circular merge so merged hits are judged on their union "
                          "coverage; hits below it are discarded (default: %(default)s)")
    flt.add_argument("--min-fragment-frac", type=float, default=0.10,
                     help="early filter: discard hits covering less than this fraction of "
                          "the subject while reading, since they can be neither a full "
                          "match nor a circular fragment. Must be <= --min-scov "
                          "(default: %(default)s)")

    circ = p.add_argument_group("circular plasmid merging")
    circ.add_argument("--min-fragment-bp", type=int, default=200,
                      help="each circular fragment must add at least this many subject bp "
                           "not covered by the other fragment (the larger of this and "
                           "--min-fragment-frac * slen is used) (default: %(default)s)")
    circ.add_argument("--max-gap", type=int, default=200,
                      help="tolerance in bp for a circular junction: allowed gap or overlap "
                           "between the two hits on the query, and allowed distance of the "
                           "hits' subject ends from the subject start/end; raise it if the "
                           "break falls inside a repeat (default: %(default)s)")

    ovl = p.add_argument_group(
        "overlap clustering",
        "Run on all hits. Hits are ranked by bitscore, then alignment length, then\n"
        "pident, then sseqid; a hit is kept unless its query overlap with an already\n"
        "kept hit reaches the threshold. Removed hits are assigned to the kept hit\n"
        "they overlap most and labelled nested / identical / contains / partial.\n"
        "Give at most one threshold; the default is --min-overlap-frac 0.5.")
    g = ovl.add_mutually_exclusive_group()
    g.add_argument("--min-overlap-bp", type=int, metavar="BP",
                   help="two hits conflict if they overlap on the query by at least BP bases")
    g.add_argument("--min-overlap-frac", type=float, metavar="FRAC",
                   help="two hits conflict if they overlap on the query by at least this "
                        "fraction (0-1] of the shorter hit's query span (default: 0.5)")
    ovl.add_argument("--max-union-coverage", type=float, default=None, metavar="FRAC",
                     help="optional extra rule: a hit that conflicts with no single kept hit "
                          "is still treated as overlapping if the union of kept hits covers "
                          "at least this fraction (0-1] of it (e.g. 0.5); off by default")
    a = p.parse_args(argv)

    log = lambda m: print(m, file=sys.stderr)
    res = run_pipeline(a.inputs, read_plasmid_ids(a.plasmids), a.min_pident,
                       a.min_scov, a.min_fragment_frac, a.min_fragment_bp,
                       a.max_gap, a.min_overlap_bp, a.min_overlap_frac,
                       a.max_union_coverage, a.chunksize, a.sep, log=log,
                       columns=a.columns)
    os.makedirs(a.outdir, exist_ok=True)
    outputs = {"unique_hits": res.unique, "merged_plasmid_hits": res.merged_plasmid_hits,
               "cluster_members": res.members, "overlap_clusters": res.clusters}
    for name, frame in outputs.items():
        path = os.path.join(a.outdir, f"{a.prefix}{name}.tsv")
        frame.to_csv(path, sep="\t", index=name != "overlap_clusters", index_label="hit_id")
        log(f"wrote {path} ({len(frame):,} rows)")


if __name__ == "__main__":
    main()
