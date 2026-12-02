#!/bin/bash
#SBATCH --job-name=footprint_env
#SBATCH --partition=standard
#SBATCH --account=uppa
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=update_env_%j.log
#
# Add packages to the existing micromamba environment of the pipeline
# (~/envs/footprint) without rebuilding it. Default: viennarna for step 16.
#
# Usage: sbatch slurm/update_env.sh [package=version ...]
#   sbatch slurm/update_env.sh                    # viennarna=2.7.0
#   sbatch slurm/update_env.sh viennarna=2.7.0

set -euo pipefail

ENV="$HOME/envs/footprint"
PACKAGES=("$@")
[ ${#PACKAGES[@]} -eq 0 ] && PACKAGES=(viennarna=2.7.0)

if [ ! -d "$ENV/conda-meta" ]; then
    echo "STOP: $ENV is not an environment. Create it as written in conf/pyrene.config" >&2
    exit 1
fi

MAMBA=$(command -v micromamba || true)
[ -z "$MAMBA" ] && [ -x "$HOME/bin/micromamba" ] && MAMBA="$HOME/bin/micromamba"
[ -z "$MAMBA" ] && [ -x "$HOME/.local/bin/micromamba" ] && MAMBA="$HOME/.local/bin/micromamba"
if [ -z "$MAMBA" ]; then
    echo "STOP: micromamba not found (PATH, ~/bin, ~/.local/bin)" >&2
    exit 1
fi

echo "== $(date '+%F %T') job ${SLURM_JOB_ID:-local}: ${PACKAGES[*]} into $ENV with $MAMBA"
"$MAMBA" install -y -p "$ENV" -c conda-forge -c bioconda "${PACKAGES[@]}"

echo "== Check"
"$ENV/bin/RNAduplex" --version
for tool in cutadapt bowtie2 samtools bedtools bedGraphToBigWig; do
    if [ -x "$ENV/bin/$tool" ]; then echo "ok $tool"; else echo "MISSING $tool" >&2; exit 1; fi
done
echo "== $(date '+%F %T') done"
