#!/bin/bash
#SBATCH --job-name=ntc_ind
#SBATCH --partition=shortq
#SBATCH --cpus-per-task=4
#SBATCH --mem=120G
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
set -euo pipefail
cd "$HOME/projects/codeg_atlas"
module load anaconda3 >/dev/null 2>&1 || true
python3 ntc_induction.py --work "$HOME/projects/codeg_atlas/work" --out "$HOME/projects/codeg_atlas/work/ntc_induction.tsv"
