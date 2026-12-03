#!/bin/bash
#SBATCH --job-name=fetch_conservation
#SBATCH --partition=standard
#SBATCH --account=uppa
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=01:00:00
#SBATCH --output=fetch_conservation_%j.log
#
# Download the genomes of the step 19 panel (assets/conservation_panel.tsv)
# from NCBI Datasets: genome FASTA, GFF3 annotation and protein FASTA of each
# assembly, in <out dir>/<accession>/. Writes <out dir>/source.tsv (date and
# md5 of every file). Assemblies already downloaded are kept.
#
# Usage (from the folder that holds data/):
#   sbatch slurm/fetch_conservation.sh [<panel>] [<out dir>]
#   bash slurm/fetch_conservation.sh                 # on the login node, if compute nodes have no internet
# Defaults: <repo>/assets/conservation_panel.tsv, data/conservation
# Then run the pipeline with --conservation_dir <out dir>.

set -euo pipefail

REPO=$(cd "$(dirname "$0")/.." && pwd)
[ -n "${SLURM_SUBMIT_DIR:-}" ] && [ -f "$SLURM_SUBMIT_DIR/repo/assets/conservation_panel.tsv" ] && REPO="$SLURM_SUBMIT_DIR/repo"
PANEL=${1:-$REPO/assets/conservation_panel.tsv}
OUT=${2:-data/conservation}
API=https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession

if [ ! -f "$PANEL" ]; then
    echo "STOP: panel not found: $PANEL" >&2
    exit 1
fi
if ! curl -s -o /dev/null --max-time 20 "$API/GCF_000005845.2/dataset_report"; then
    echo "STOP: NCBI not reachable from $(hostname). Run it on the login node: bash slurm/fetch_conservation.sh" >&2
    exit 1
fi
mkdir -p "$OUT"

failed=0
while IFS=$'\t' read -r acc species _rest; do
    [ "$acc" = "accession" ] && continue
    [ -z "$acc" ] && continue
    dir="$OUT/$acc"
    if [ -s "$dir/genomic.fna" ] && [ -s "$dir/genomic.gff" ] && [ -s "$dir/protein.faa" ]; then
        echo "kept:       $acc ($species)"
        continue
    fi
    tmp=$(mktemp -d)
    url="$API/$acc/download?include_annotation_type=GENOME_FASTA&include_annotation_type=GENOME_GFF&include_annotation_type=PROT_FASTA"
    if ! curl -sf --retry 3 --max-time 600 -o "$tmp/pkg.zip" "$url"; then
        echo "FAILED:     $acc ($species): download" >&2
        failed=1; rm -rf "$tmp"; continue
    fi
    python3 -m zipfile -e "$tmp/pkg.zip" "$tmp/x"
    data="$tmp/x/ncbi_dataset/data/$acc"
    fna=$(find "$data" -name '*_genomic.fna' | sort | head -n 1 || true)
    if [ -z "$fna" ] || [ ! -s "$data/genomic.gff" ] || [ ! -s "$data/protein.faa" ]; then
        echo "FAILED:     $acc ($species): the package lacks the FASTA, GFF or proteins" >&2
        failed=1; rm -rf "$tmp"; continue
    fi
    mkdir -p "$dir"
    mv "$fna" "$dir/genomic.fna"
    mv "$data/genomic.gff" "$dir/genomic.gff"
    mv "$data/protein.faa" "$dir/protein.faa"
    rm -rf "$tmp"
    echo "downloaded: $acc ($species)"
done < "$PANEL"

# Provenance: date and md5 of every file
{
    printf 'accession\tfile\tmd5\tdownloaded\n'
    while IFS=$'\t' read -r acc _rest; do
        [ "$acc" = "accession" ] && continue
        for f in genomic.fna genomic.gff protein.faa; do
            [ -s "$OUT/$acc/$f" ] || continue
            printf '%s\t%s\t%s\t%s\n' "$acc" "$f" "$(md5sum "$OUT/$acc/$f" | cut -d' ' -f1)" \
                "$(date -r "$OUT/$acc/$f" +%Y-%m-%d)"
        done
    done < "$PANEL"
} > "$OUT/source.tsv"

echo "source: $OUT/source.tsv"
exit $failed
