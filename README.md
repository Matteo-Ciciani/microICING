# microICING - Microbial Insertion Clusters Inferred by Comparative Genomics

microICING is a dataset of 9,008,672 **insertion clusters (ICs)** identified through large-scale comparative genomics of 1.35 million isolate genomes and metagenome-assembled genomes (MAGs), capturing a huge diversity of prokaryotic mobile genetic elements (MGEs). It includes sequence representatives, genomic context, functional annotations, and scripts to profile the ICs present in a genome.


The dataset provides the nucleotide sequence of every IC, its proteins and genes, and a large set of annotations: taxonomy, clustering, evidence for the insertion, several classifications, gene content and more. This repository also contains the tools to search a genome against the collection: they run BLAST, reduce the many overlapping hits to a non-overlapping set, merge plasmid matches that were split by a different origin of the circular sequence, and report how much of the genome is covered.

**Contents:** [The dataset](#the-microicing-dataset) · [Finding the elements in a genome](#finding-microicing-elements-in-a-genome) ([setup](#setup), [wrapper](#searching-a-genome-search_genomepy)) · [The individual scripts](#the-individual-scripts) · [Notes](#notes-and-limitations) · [Tests](#tests)

---

## The microICING dataset

Every IC has an id, the `IC-ID`. It is the common key of the files below: the header of each sequence in the FASTA file, the `IC-ID` column of the IC annotation table, the `IC` column of the gene annotation table, and the content of the plasmid id list. All files are bzip2-compressed and available on Zenodo.

| File | Contents |
|---|---|
| [`microICING_sequences.fna.bz2`](https://zenodo.org/records/25094950/files/microICING_sequences.fna.bz2?download=1) | FASTA with the nucleotide sequence of the representative of each IC, from the 80% identity clustering. |
| [`microICING_proteins.faa.bz2`](https://zenodo.org/records/25094950/files/microICING_proteins.faa.bz2?download=1) | FASTA with the sequence of every protein encoded by every element in `microICING_sequences.fna.bz2`. |
| [`microICING_gene_annotation.tsv.bz2`](https://zenodo.org/records/25094950/files/microICING_gene_annotation.tsv.bz2?download=1) | Table with the coordinates and annotation of each gene in the ICs ([columns](#gene-annotation-table)). |
| [`microICING_annotation.tsv.bz2`](https://zenodo.org/records/25094950/files/microICING_annotation.tsv.bz2?download=1) | Table with one row per IC: clustering, taxonomy, sequence features, evidence for the insertion, classification and more ([columns](#ic-annotation-table)). |
| [`PlasmidScope_PlasAnn_annotation.tsv.bz2`](https://zenodo.org/records/25094950/files/PlasmidScope_PlasAnn_annotation.tsv.bz2?download=1) | Annotations generated with PlasAnn of putative plasmid sequences present in PlasmidScope. |
| [`Plasmid_IDs.txt.bz2`](https://zenodo.org/records/25094950/files/Plasmid_IDs.txt.bz2?download=1) | IDs of the ICs annotated as plasmids. |

### IC annotation table

`microICING_annotation.tsv.bz2` has one row per IC. Its columns are listed here grouped by topic; the order in the file may differ.

**Identity and clustering**

| Column | Description |
|---|---|
| `IC-ID` | Id of the IC. These are the ids in the headers of `microICING_sequences.fna.bz2`. |
| `# 90% sequences`, `# 98% sequences`, `# unclusterd sequences` | Number of sequences at each clustering step. |
| `Mean length` | Average length of the sequences in the cluster. |

**Taxonomy**

| Column | Description |
|---|---|
| `SGBs` | Taxonomy of each species-level genome bin (SGB) the sequences come from, as a comma-separated list of full taxonomic ids such as `k__Bacteria\|p__Pseudomonadota\|c__Gammaproteobacteria\|o__Moraxellales\|f__Moraxellaceae\|g__Acinetobacter\|s__Acinetobacter_baumannii\|t__SGB10343`. |
| `# SGBs` | Number of unique species from which the sequences clustered in the IC come. |

**Sequence features**

| Column | Description |
|---|---|
| `Low complexity fraction` | Fraction of the sequence that is masked by `dustmasker`. |
| `Normalized entropy` | Sequence entropy based on k-mer composition, normalized to 0-1. |

**Evidence for the insertion**

| Column | Description |
|---|---|
| `Max homologous flank length` | Length of the largest conserved flanking sequence for the elements in the cluster. It is computed as the shorter of the left and right flank for each alignment, and the maximum across alignments. A value of 10 kbp means that there is one alignment with at least 10 kbp of conserved sequence on both sides. |
| `Max homologous flank identity` | The same, for percent identity. |
| `# unique query genomes` | Number of unique query genomes in the initial alignment used to identify the insertion. |
| `# unique subject genomes` | Number of unique subject genomes in that alignment. Insertions are predicted from the queries, so 1 query genome and 15 subject genomes means that one genome has the insertion and 15 do not. |
| `# independent query-subject pairs` | Number of independent alignments supporting the insertion. It is the minimum of the two previous values. |
| `Query kmer freq`, `Subject kmer freq`, `IC kmer freq` | k-mer frequency (k=21) in and around the insertion, used to assess the presence of concatemers. |

**Classification**

| Column | Description |
|---|---|
| `Literature IDs` | Ids of literature MGEs with high homology to the insertions. |
| `Homology Classification` | Classification based on homology with known MGEs. |
| `Motif Classification` | Classification using covariance models of mobile introns, MITE-tracker for MITEs and HMM profiles for inteins. |
| `RF Classification` | Classification from the RF classifier. |
| `Final Classification` | Final classification, combining all of the above. |

**Gene content**

| Column | Description |
|---|---|
| `Fraction coding` | Fraction of coding sequences in the cluster. |
| `Fraction overlap gene` | Fraction of sequences partially overlapping genes in the cluster. |

**Other**

| Column | Description |
|---|---|
| `HGT (isolates)` | Whether the IC is horizontally transferred between isolate genomes of species belonging to different families. |
| `Match human genome` | Whether the sequence has a match in the human genome (likely contamination). |

### Gene annotation table

`microICING_gene_annotation.tsv.bz2` has one row per gene in the ICs.

| Column | Description |
|---|---|
| `SeqID` | Gene/protein id. |
| `Type` | Coding sequence or non-coding RNA. |
| `Start`, `End`, `Strand` | 1-indexed coordinates of the gene in the nucleotide sequence of the IC in `microICING_sequences.fna.bz2`, and its strand. |
| `Annotation` | For proteins, the annotation against UniRef50 and UniRef90, formatted as `UniRef50_ID,UniRef90_ID__product annotation`. For RNAs, the Prokka annotation, formatted as `tRNA__tRNA-Phe(gaa)`. |
| `IC` | `IC-ID` of the insertion cluster the gene belongs to. |


### Plasmid files

- `Plasmid_IDs.txt.bz2` lists the ICs classified as plasmids. The tools below use it as the plasmid list, so that plasmid matches split by a different origin of the circular sequence are merged (`--plasmids Plasmid_IDs.txt.bz2`).
- `PlasmidScope_PlasAnn_annotation.tsv.bz2` contains the annotations generated with `PlasAnn` for putative plasmid sequences present in `PlasmidScope`.

---

## Finding microICING elements in a genome

The scripts in this repository search a genome against the microICING sequences and summarise the matches.

| File | Purpose |
|---|---|
| `setup.sh`, `environment.yml` | One-time setup: conda environment, data download, build BLAST database. |
| [`search_genome.py`](#searching-a-genome-search_genomepy) | **The wrapper:** runs BLAST, `blast_unique_hits.py` and `genome_coverage.py` on a genome with one command. |
| [`blast_unique_hits.py`](#blast_unique_hitspy) | Filters BLAST hits, merges split plasmid hits and reduces the rest to a non-overlapping set. |
| [`genome_coverage.py`](#genome_coveragepy) | Computes the fraction of each genome sequence covered by those hits. |

### Setup

Setup needs [conda](https://conda-forge.org/download/) (Miniforge or Miniconda) and about **40 GB** of free disk space (for the blast database). It has been tested on Linux. Run it once, giving the folder where the data and the BLAST database are to be stored:

```bash
bash setup.sh /path/to/microicing_data
```

This may take a while, and only needs to be done once. The script:

1. creates the conda environment `microicing` from `environment.yml` (Python, pandas, numpy, BLAST+, and the tools used for downloading);
2. downloads `microICING_sequences.fna.bz2` and `Plasmid_IDs.txt.bz2` from Zenodo into the folder, and verifies them with their MD5 checksums;
3. builds the BLAST database from the sequences. The compressed file is streamed into `makeblastdb`, so the large FASTA file is never unpacked on disk.

```
/path/to/microicing_data/
├── microICING_sequences.fna.bz2    downloaded sequences (no longer needed once the database is built)
├── Plasmid_IDs.txt.bz2             downloaded plasmid ids
└── blastdb/microICING.*            the BLAST database
```

The script can safely be run again: finished steps are skipped, an interrupted download is resumed and an interrupted database build starts over. Afterwards, activate the environment whenever you use the tools:

```bash
conda activate microicing
```

If you prefer to set things up yourself, you need Python 3 with pandas and numpy, and BLAST+. Build the BLAST database from the sequences without `-parse_seqids`:

```bash
bunzip2 -k microICING_sequences.fna.bz2
makeblastdb -in microICING_sequences.fna -dbtype nucl -title microICING -out microICING
```

### Searching a genome: `search_genome.py`

Give it a genome FASTA file (`.gz`, `.bz2` and `.xz` are accepted; every sequence is a query, so all the contigs of a draft assembly are searched), the folder used for the setup, and an output folder:

```bash
conda activate microicing
python search_genome.py my_genome.fasta --data-dir /path/to/microicing_data --outdir results \
    --threads 16 --min-pident 80 --min-overlap-frac 0.5
```

It runs three steps and writes everything to `--outdir`:

1. `blastn` of the genome against the microICING database;
2. `blast_unique_hits.py`, which filters the hits, merges split plasmid matches and reduces them to a non-overlapping set;
3. `genome_coverage.py`, which computes how much of each sequence is covered.

| Result file | Contents |
|---|---|
| `unique_hits.tsv` | **The main result:** the non-overlapping hits of the genome against the ICs. The `sseqid` of each hit is the `IC-ID`. |
| `coverage.tsv` | For each sequence of the genome: its length, the covered bases, the fraction covered, and the number of covered regions and of hits ([columns](#genome_coveragepy)). |
| `merged_plasmid_hits.tsv`, `cluster_members.tsv`, `overlap_clusters.tsv` | What was merged, what was removed because it overlaps a kept hit, and the clusters of overlapping hits ([details](#outputs)). |
| `blast_hits.tsv` | The raw BLAST output. |
| `commands.txt` | The exact commands that were run, so that any step can be repeated by hand. |

**Options**

| Option | Meaning |
|---|---|
| `--outdir` (`-o`) | Output folder, created if missing. Required. Files of an earlier run in it are overwritten. |
| `--data-dir` | The folder given to `setup.sh`; provides the BLAST database and the plasmid ids. |
| `--db`, `--plasmids` | Use another BLAST database or plasmid list instead of the ones in `--data-dir` (the database path must not contain spaces). |
| `--threads` | Threads for `blastn` (default 1). |
| `--min-pident`, `--min-scov`, `--min-fragment-frac`, `--min-fragment-bp`, `--max-gap`, `--min-overlap-frac` or `--min-overlap-bp`, `--max-union-coverage` | Thresholds of `blast_unique_hits.py`, explained in [Choosing parameters](#choosing-parameters). They are passed on only when given, so the defaults are those of that script. |
| `--coverage-mode` | What counts as covered: `spans` (default) or `representatives` ([details](#genome_coveragepy)). |
| `--reuse-blast` | Skip BLAST and use the `blast_hits.tsv` already in the output folder. This is the quick way to try other thresholds. |
| `-- <blastn options>` | Everything after a literal `--` is passed to `blastn`, for example `-- -evalue 1e-10 -max_target_seqs 1000`. BLAST's own defaults apply otherwise (`-evalue 10`, `-max_target_seqs 500`). The options `-query`, `-db`, `-out`, `-outfmt` and `-num_threads` are set by the script. |

---

## Individual scripts

`search_genome.py` calls two scripts that can also be used on their own, on any BLAST output (not only against microICING). They need Python 3 with `pandas` and `numpy` (developed and tested with Python 3.12, pandas 3.0.6 and numpy 2.5.4; other versions have not been tried) and no installation. Run BLAST with a tabular output that includes at least the fields below, then the two scripts:

```bash
OUTFMT="6 qseqid sseqid pident nident qlen slen length mismatch gapopen qstart qend sstart send sstrand evalue bitscore"

blastn -query genome.fasta -db /path/to/microicing_data/blastdb/microICING -out hits.tsv -outfmt "$OUTFMT"

python blast_unique_hits.py hits.tsv --columns "$OUTFMT" \
    --plasmids /path/to/microicing_data/Plasmid_IDs.txt.bz2 --outdir results \
    --min-pident 95 --min-scov 0.8 --min-overlap-frac 0.5

python genome_coverage.py results/overlap_clusters.tsv --query-lengths genome.fasta --out coverage.tsv
```

The plasmid list contains the subject ids (the `sseqid` values) that are circular plasmids, one per line. It may be empty if there are none.

### blast_unique_hits.py

#### Input

One or more tab-separated BLAST tables (`.gz`, `.bz2` and `.xz` are read directly). Coordinates are 1-based inclusive, as BLAST reports them.

**Required columns:** `qseqid sseqid pident length mismatch gapopen qstart qend sstart send slen evalue bitscore sstrand`
**Optional columns:** `nident`, `qlen` (summed when hits are merged, and used by `genome_coverage.py` as the query length).

The tool needs to know the column names:

- **File with a header line:** nothing else to do. All required columns must be in the header, otherwise the tool stops and says which are missing. If the first column is an unnamed index column, it is used as the hit id and must contain integers.
- **Raw BLAST output without a header:** pass `--columns` with the column names in file order. You can give the same string you gave to BLAST's `-outfmt` (a leading `6` is ignored and `std` stands for the 12 standard fields). Hits are numbered 1, 2, 3... in input order.

The files are read in chunks (`--chunksize`) and hits that fail the first two filters below are discarded immediately, so very large files can be processed without keeping them in memory. A file that contains a header but no hits is accepted; an empty (0-byte) file, which is what BLAST writes when nothing matched, is skipped with a warning.

#### What it does

1. **Early filters (while reading).** Keep hits with `pident >= --min-pident` that cover at least `--min-fragment-frac` of the subject. Everything else is dropped and not stored. A hit covering less than that can neither be a full match nor one half of a circular plasmid match.
2. **Merge circularly permuted plasmid hits** (only for subjects listed in `--plasmids`, see below).
3. **Subject-coverage filter.** Keep hits with `scov >= --min-scov`, where `scov = (|send - sstart| + 1) / slen`. Merged hits are judged on their combined coverage, which is why this filter comes after the merge.
4. **Overlap analysis.** The remaining hits are ranked by `bitscore`, then alignment `length`, then `pident`, then `sseqid`. Going down the ranking, separately for each query, a hit is kept (a **representative**) unless it **conflicts** with a hit that was already kept, meaning their overlap on the query reaches the threshold. The representatives are the non-overlapping set. Every removed hit becomes a **member** of the representative it overlaps most.
5. **Annotation.** Each member is labelled by how it relates to its representative:

   | `overlap_type` | Meaning |
   |---|---|
   | `nested` | lies completely inside the representative |
   | `identical` | has exactly the representative's interval on the query |
   | `contains` | completely contains the representative, which outranked it |
   | `partial` | overlaps without either containing the other |

   `nested_in` lists every representative that strictly contains the member (an identical interval does not count), and `also_overlaps` lists the other representatives it touches in any way.

#### Circular plasmid merging

If a plasmid reference was assembled with a different starting point, BLAST reports the match as two hits that meet across the origin of the reference:

```
reference (circular):   1 ................ k ................ slen
                        [ part B (1..k) ]   [ part A (k+1..slen) ]

query (other origin):   [ part A  ][ part B ]      -> one merged hit
```

Two hits of the same query, subject and strand are merged when part A ends within `--max-gap` of the subject's end, part B starts within `--max-gap` of the subject's start, B follows A on the query with a gap or overlap of at most `--max-gap`, and each contributes at least `max(--min-fragment-bp, --min-fragment-frac * slen)` subject bases that the other does not cover. If several pairs qualify, the one with the largest combined subject coverage wins. Only one pair is merged per query/plasmid combination, so additional copies of the plasmid stay as ordinary hits.

The merged hit gets a new id (`max(id) + 1`, ...), spans the query from the first start to the last end (`length = qend - qstart + 1`), takes a length-weighted mean `pident`, the summed `bitscore`, the smallest `evalue`, and a subject coverage computed from the **union** of the two parts. Its `sstart`/`send` are synthetic and always satisfy `sstart < send`, also for the minus strand, which is stored in `sstrand`. The original two hits are written to `merged_plasmid_hits.tsv`.

#### Outputs

Four tab-separated files are written to `--outdir` (the first column is `hit_id`, except in the cluster table):

| File | Contents |
|---|---|
| `unique_hits.tsv` | **The main result.** One row per representative: all input columns plus `scov`, `merged`, `merged_from` (ids of the two original hits for a merged hit), `cluster_id`, `n_overlapping` (number of members) and `n_nested` (how many of those are nested). |
| `merged_plasmid_hits.tsv` | The original hits that were merged, with `merged_into` pointing to the id of the merged hit. |
| `cluster_members.tsv` | Every hit removed in the overlap analysis, with `cluster_id`, `representative` (and `representative_idx`, its hit id), `overlap_with_rep` (bp), `overlap_type`, `nested_in`, `also_overlaps` and `assign_reason`. |
| `overlap_clusters.tsv` | One row per representative: its coordinates, the `span_start`/`span_end` of the cluster (the minimum and maximum query coordinate over the representative and its members), `n_members`, `n_nested`, and the members as sseqids (`members`) and as hit ids (`member_idx`). `qlen` is included when the input had it. |

Hits removed by the early filters or by the coverage filter are not written anywhere. Progress and counts are printed to stderr.

#### Choosing parameters

Only the options that need some explanation are listed here. See `--help` for all of them.

| Option | Default | Notes |
|---|---|---|
| `--min-pident` | 0.80 | Minimum percent identity. Values up to 1 are read as fractions (0.8 means 80%), larger values as percent (95 means 95%). |
| `--min-scov` | 0.80 | Minimum subject coverage after the plasmid merge. |
| `--min-fragment-frac` | 0.10 | Early filter on subject coverage, and the minimum contribution of each half of a circular match as a fraction of the subject. Must not exceed `--min-scov`. |
| `--min-fragment-bp` | 200 | Minimum contribution in bases of each half of a circular match (the larger of this and the fraction above applies). |
| `--max-gap` | 200 | Tolerance in bases for a circular junction. Raise it if the break falls inside a repeat. |
| `--min-overlap-frac` | 0.5 | Two hits conflict if they overlap on the query by at least this fraction of the **shorter** hit (a number in (0, 1]). A hit completely inside another one always conflicts with it. |
| `--min-overlap-bp` | not set | Alternative to the fraction (give one of the two): conflict if the overlap is at least this many bases. |
| `--max-union-coverage` | off | Optional extra rule. A small hit lying between two representatives may overlap each of them only a little, so it conflicts with neither, yet be mostly covered by both together. With this option, a hit that is covered at least this fraction by the union of the representatives is also made a member. |

### genome_coverage.py

Reads `overlap_clusters.tsv` and reports, for every query sequence, the fraction of its length that is covered by hits.

```bash
python genome_coverage.py results/overlap_clusters.tsv --query-lengths contigs.fa.fai --out coverage.tsv
```

**Coverage options** (`--mode`):

- `spans` (default): the span of each cluster, from the first to the last base of the representative and its members. This includes the bases between them.
- `representatives`: only the coordinates of the representative hits.

In both modes, intervals are merged per query before counting, so a base is never counted twice and touching intervals form one region.

**Query lengths** come from the `qlen` column of the cluster table when the BLAST output had one. Otherwise, or to override it, give `--query-lengths` with a FASTA file, a `.fai` index, or a two-column table (`name<TAB>length`, compressed files accepted). Queries listed there that have no hits count as 0% covered and are included in the overall total. Names are always treated as text, so contigs called `1`, `2` or `007` match correctly. The lengths are checked strictly: each must be a positive whole number, names must be unique, and a malformed line is an error. Only the first line of a two-column table may be a header.

**Output:** a table with one row per query, written to `--out` or to standard output, and a one-line summary on stderr that pools all queries:

| Column | Meaning |
|---|---|
| `qlen` | length of the query |
| `covered_bp`, `covered_frac` | covered bases and their fraction of `qlen` |
| `n_regions` | number of separate covered regions after merging |
| `n_clusters` | number of clusters (rows in the cluster table) on this query |

---

