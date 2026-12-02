#!/bin/bash
#SBATCH --job-name=act_blunt
#SBATCH --partition=mediumq
#SBATCH --cpus-per-task=8
#SBATCH --mem=250G
#SBATCH --time=08:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# A2 activation-blunting control (R2 concern 3, R3 major 5).
# One shard of sufficient statistics is held at a time: scaled_sum is (guides, 3, 9553), about
# 5 GB per shard in float64, and the per-regulator effect matrices accumulated across donors are
# 617 x 9553 per sub-state per state, so the peak is dominated by the shard currently open.
set -euo pipefail
cd "$HOME/projects/codeg_atlas"
module load anaconda3 >/dev/null 2>&1 || true
mkdir -p logs
python3 activation_blunting.py \
  --work        "$HOME/projects/codeg_atlas/work" \
  --census      "$HOME/projects/codeg_atlas/per_regulator_enrichment_all.csv" \
  --orientation "$HOME/projects/codeg_atlas/per_regulator_orientation.csv" \
  --ensg-map    "$HOME/projects/codeg_atlas/regulator_ensg_map.csv" \
  --edges       "$HOME/projects/codeg_atlas/census_master_edges.csv.gz" \
  --out         "$HOME/projects/codeg_atlas/work/activation_blunting${SMOKE_SUFFIX:-}.json" \
  ${MAX_REG:+--max-regulators $MAX_REG}
