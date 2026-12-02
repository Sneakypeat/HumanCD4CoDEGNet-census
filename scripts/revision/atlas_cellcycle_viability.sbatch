#!/bin/bash
#SBATCH --job-name=cc_viab
#SBATCH --partition=mediumq
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=6:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
# Per-cell cell-cycle scores, control-cell gene stats and per-perturbation cell counts over the
# verified raw atlas (R2.3 viability, R3.5 depth and phase, R3.6 detection). Reads control cells
# and the cells of the 617 census-eligible regulators plus a positive-control panel only.
#
# Submit as three dependent jobs (shards run in parallel):
#   j1=$(sbatch --parsable --array=0-7 --export=ALL,STAGE=pass1 atlas_cellcycle_viability.sbatch)
#   j2=$(sbatch --parsable --array=0-7 --dependency=afterok:$j1 --export=ALL,STAGE=pass2 atlas_cellcycle_viability.sbatch)
#   sbatch --dependency=afterok:$j2 --export=ALL,STAGE=merge atlas_cellcycle_viability.sbatch
set -euo pipefail
cd "$HOME/projects/codeg_atlas"
module load anaconda3 >/dev/null 2>&1 || true
mkdir -p logs work/cellcycle_viability
SHARDS=(D1_Rest D1_Stim48hr D2_Rest D2_Stim48hr D3_Rest D3_Stim48hr D4_Rest D4_Stim48hr)
EXTRA=()
if [ "${STAGE}" != "merge" ]; then EXTRA=(--shard "${SHARDS[$SLURM_ARRAY_TASK_ID]}"); fi
python3 atlas_cellcycle_viability.py \
  --data        "$HOME/projects/codeg_atlas/data" \
  --extract-dir "$HOME/projects/codeg_atlas/scripts" \
  --ensg-map    "$HOME/projects/codeg_atlas/regulator_ensg_map.csv" \
  --out-dir     "$HOME/projects/codeg_atlas/work/cellcycle_viability" \
  --stage "${STAGE}" "${EXTRA[@]}"
