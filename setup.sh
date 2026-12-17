#!/usr/bin/env bash
#
# One-time setup for the microICING tools:
#   1. create the conda environment described in environment.yml
#   2. download the sequences and the plasmid ids from Zenodo and verify them (MD5)
#   3. build the BLAST database from the sequences
#
# Usage:   bash setup.sh <data_dir>
#
# <data_dir> is where everything is downloaded and built. Afterwards it contains
#   <data_dir>/microICING_sequences.fna.bz2   downloaded sequences
#   <data_dir>/Plasmid_IDs.txt.bz2            downloaded plasmid ids
#   <data_dir>/blastdb/microICING.*           BLAST database
#
# The script can be run again safely: a finished step is skipped, an interrupted
# download is resumed, and an interrupted database build is started over.
#
set -euo pipefail

# ------------------------------------------------------------------ configuration
RECORD_ID="25094950"
SEQ_FILE="microICING_sequences.fna.bz2"
SEQ_MD5="md5:fa8c97f878ec0d4eda44384dc16af8a0"
PLASMID_FILE="Plasmid_IDs.txt.bz2"
PLASMID_MD5="md5:418be4fc09cfc1666df7b5cec865a2cc"

DB_NAME="microICING"
EXPECTED_GB=100
ZENODO_BASE="${ZENODO_BASE:-https://zenodo.org/records}"   # change only to use a mirror
# ---------------------------------------------------------------------------------

usage() {
    cat <<EOF
Usage: $(basename "$0") <data_dir>

One-time setup: creates the conda environment, downloads and verifies the
microICING sequences and plasmid ids into <data_dir>, and builds the BLAST
database there. Needs conda and about ${EXPECTED_GB} GB of free disk space. The full
path of <data_dir> must not contain spaces (BLAST cannot open such a database).
EOF
}

info() { printf '\n==> %s\n' "$*"; }
die()  { printf 'ERROR: %s\n' "$*" >&2; exit 1; }

case "${1:-}" in
    -h|--help) usage; exit 0 ;;
    "")        usage >&2; exit 1 ;;
esac
[[ $# -eq 1 ]] || { usage >&2; exit 1; }

# configuration must have been filled in
[[ "$RECORD_ID" =~ ^[0-9]+$ ]] \
    || die "RECORD_ID is not set. Edit the configuration block at the top of $0 (numeric Zenodo record id)."
for md5 in "$SEQ_MD5" "$PLASMID_MD5"; do
    [[ "$md5" =~ ^[0-9a-fA-F]{32}$ ]] \
        || die "An MD5 checksum is not set. Edit the configuration block at the top of $0."
done

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ENV_FILE="$SCRIPT_DIR/environment.yml"
[[ -f "$ENV_FILE" ]] || die "environment.yml not found next to the script ($ENV_FILE)."
ENV_NAME="$(sed -n 's/^name:[[:space:]]*//p' "$ENV_FILE" | head -n 1 | tr -d '\r')"
[[ -n "$ENV_NAME" ]] || die "no 'name:' found in $ENV_FILE."

# BLAST cannot open a database whose path contains spaces, so refuse such a directory
# before anything is created
reject_spaces() {
    case "$1" in
        *[[:space:]]*) die "BLAST cannot use database paths that contain spaces ('$1'). Choose a directory whose full path has no spaces." ;;
    esac
}
case "$1" in /*) reject_spaces "$1" ;; *) reject_spaces "$PWD/$1" ;; esac
mkdir -p "$1"
DATA_DIR="$(cd "$1" && pwd)"
reject_spaces "$DATA_DIR"

cat <<EOF
============================================================================
 microICING setup
   * This may take a while: it downloads the sequence collection and builds
     the BLAST database from it.
   * It needs to be run only once.
   * Expected disk usage: ~${EXPECTED_GB} GB in
       ${DATA_DIR}
============================================================================
EOF

free_gb=$(( $(df -Pk "$DATA_DIR" | awk 'NR == 2 {print $4}') / 1024 / 1024 ))
if (( free_gb < EXPECTED_GB )); then
    echo "WARNING: only ${free_gb} GB are free in ${DATA_DIR}; about ${EXPECTED_GB} GB are expected."
fi

# ------------------------------------------------------------------ 1. conda environment
info "[1/3] Conda environment '${ENV_NAME}'"
command -v conda > /dev/null \
    || die "conda not found. Install Miniforge or Miniconda first: https://conda-forge.org/download/"
if conda env list | awk -v n="$ENV_NAME" '$1 == n {found = 1} END {exit !found}'; then
    echo "already exists, left unchanged (to update it: conda env update -n ${ENV_NAME} -f ${ENV_FILE} --prune)"
else
    conda env create -f "$ENV_FILE"
fi
eval "$(conda shell.bash hook)"
set +u                         # conda's activation scripts use unset variables
conda activate "$ENV_NAME"
set -u
for tool in python curl bzip2 makeblastdb; do
    command -v "$tool" > /dev/null \
        || die "'${tool}' is missing from the '${ENV_NAME}' environment (try: conda env update -n ${ENV_NAME} -f ${ENV_FILE} --prune)."
done

# ------------------------------------------------------------------ 2. download + verify
md5_of() {
    python - "$1" <<'PY'
import hashlib, sys
h = hashlib.md5()
with open(sys.argv[1], "rb") as f:
    for chunk in iter(lambda: f.read(1 << 24), b""):
        h.update(chunk)
print(h.hexdigest())
PY
}

download_and_verify() {        # <file name> <expected md5>
    local name="$1" want dest got url
    want="$(printf '%s' "$2" | tr 'A-F' 'a-f')"
    dest="$DATA_DIR/$name"
    url="${ZENODO_BASE}/${RECORD_ID}/files/${name}?download=1"

    if [[ -f "$dest" ]]; then
        got="$(md5_of "$dest")"
        if [[ "$got" == "$want" ]]; then
            echo "${name}: already downloaded, checksum OK"
            return 0
        fi
        echo "${name}: checksum does not match, downloading it again"
        rm -f "$dest"
    fi

    echo "${name}: downloading (if interrupted, run the script again to resume)"
    local progress=(--silent --show-error)
    [[ -t 2 ]] && progress=(--progress-bar)
    curl --fail --location --retry 5 --retry-delay 10 --retry-all-errors \
         --continue-at - "${progress[@]}" -o "${dest}.part" "$url" \
        || die "download failed: ${url} (run the script again to resume)"
    mv "${dest}.part" "$dest"

    got="$(md5_of "$dest")"
    [[ "$got" == "$want" ]] \
        || die "${name}: checksum mismatch after download (expected ${want}, got ${got}). Check the MD5 in the configuration block; running the script again downloads the file again."
    echo "${name}: checksum OK"
}

info "[2/3] Downloading and verifying the data"
download_and_verify "$SEQ_FILE" "$SEQ_MD5"
download_and_verify "$PLASMID_FILE" "$PLASMID_MD5"

# ------------------------------------------------------------------ 3. BLAST database
info "[3/3] BLAST database '${DB_NAME}'"
DB_DIR="$DATA_DIR/blastdb"
if [[ -d "$DB_DIR" ]]; then
    echo "already built: ${DB_DIR} (delete this directory to build it again)"
else
    DB_TMP="$DATA_DIR/blastdb.tmp"         # renamed to blastdb only when complete
    rm -rf "${DB_TMP:?}"
    mkdir "$DB_TMP"
    echo "building from the compressed sequences (streamed, not unpacked on disk); this is the slow step"
    # No -parse_seqids: it rewrites some ids (e.g. IC_000002 becomes ref|IC_000002|),
    # and the sseqid in the BLAST output must be the IC-ID.
    bzip2 -dc "$DATA_DIR/$SEQ_FILE" \
        | makeblastdb -in - -title "$DB_NAME" -dbtype nucl \
                      -out "$DB_TMP/$DB_NAME" -logfile "$DB_TMP/makeblastdb.log" \
        || die "makeblastdb failed (log: ${DB_TMP}/makeblastdb.log)"
    mv "$DB_TMP" "$DB_DIR"
fi

cat <<EOF

============================================================================
 Setup complete.

   BLAST database : ${DB_DIR}/${DB_NAME}
   Plasmid ids    : ${DATA_DIR}/${PLASMID_FILE}

 Use them with:
   conda activate ${ENV_NAME}
   blastn -query genomes.fasta -db ${DB_DIR}/${DB_NAME} -outfmt "6 ..." -out hits.tsv
   python blast_unique_hits.py hits.tsv ... --plasmids ${DATA_DIR}/${PLASMID_FILE}

 The downloaded ${SEQ_FILE} is no longer needed to use the database;
 keep it if you may want to rebuild the database, otherwise delete it to save space.
============================================================================
EOF
