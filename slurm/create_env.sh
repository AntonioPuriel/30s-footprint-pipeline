#!/bin/bash
#SBATCH --job-name=create_env
#SBATCH --partition=standard
#SBATCH --account=uppa
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=create_env_%j.log
#
# Create a new micromamba environment in ~/envs for one step of the pipeline.
# A tool for a new step goes in its own environment, not in ~/envs/footprint:
# changing an environment that tasks already use seems to invalidate the
# -resume cache of every task (run 680912, 02/12/2026, after adding viennarna).
#
# Usage: sbatch slurm/create_env.sh <name> <package=version> [...]
#   sbatch slurm/create_env.sh meme meme=5.5.9      # step 18
# Then point the process to it in conf/pyrene.config (withName: '<PROCESS>').

set -euo pipefail

if [ $# -lt 2 ]; then
    echo "Usage: sbatch slurm/create_env.sh <name> <package=version> [...]" >&2
    exit 1
fi
NAME=$1; shift
ENV="$HOME/envs/$NAME"

if [ -e "$ENV" ]; then
    echo "STOP: $ENV already exists. To add packages to it: sbatch slurm/update_env.sh (edit ENV there)" >&2
    exit 1
fi

MAMBA=$(command -v micromamba || true)
[ -z "$MAMBA" ] && [ -x "$HOME/bin/micromamba" ] && MAMBA="$HOME/bin/micromamba"
[ -z "$MAMBA" ] && [ -x "$HOME/.local/bin/micromamba" ] && MAMBA="$HOME/.local/bin/micromamba"
if [ -z "$MAMBA" ]; then
    echo "STOP: micromamba not found (PATH, ~/bin, ~/.local/bin)" >&2
    exit 1
fi

echo "== $(date '+%F %T') job ${SLURM_JOB_ID:-local}: $* into $ENV with $MAMBA"
"$MAMBA" create -y -p "$ENV" -c conda-forge -c bioconda "$@"

echo "== Installed"
"$MAMBA" list -p "$ENV" | grep -E "^ *($(printf '%s|' "${@%%=*}" | sed 's/|$//')) " || true
echo "== $(date '+%F %T') done"
