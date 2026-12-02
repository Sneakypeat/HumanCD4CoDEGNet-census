#!/bin/bash
#SBATCH --job-name=guide_extract
#SBATCH --partition=shortq
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# B4 / R3.2: extract per-guide DE statistics for the 618 eligible regulators, Rest and Stim48hr.
set -euo pipefail
cd "$HOME/projects/codeg_atlas/revision_f3"
module load anaconda3 >/dev/null 2>&1 || true
mkdir -p logs
python3 guide_level_extract.py \
  --h5mu     "$HOME/projects/codeg_donorsplit/data/GWCD4i.DE_stats.by_guide.h5mu" \
  --eligible "$HOME/projects/codeg_atlas/revision_f3/eligible_regulators_618.tsv" \
  --out      "$HOME/projects/codeg_atlas/revision_f3/guide_level_extract.npz"
