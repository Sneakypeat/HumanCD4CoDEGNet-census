#!/bin/bash
#SBATCH --job-name=b9_imm
#SBATCH --partition=mediumq
#SBATCH --array=0-7
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
# B9 stage 1 (R3 major 1): pseudobulk units (guide x donor x lane) for the interaction model,
# one array task per shard, read from the verified raw atlas. Stage 2 is
# interaction_mixed_model_fit.R, run on the pulled outputs.
set -euo pipefail
cd "$HOME/projects/codeg_atlas"
module load anaconda3 >/dev/null 2>&1 || true
mkdir -p logs work/interaction_mm
SHARDS=(D1_Rest D1_Stim48hr D2_Rest D2_Stim48hr D3_Rest D3_Stim48hr D4_Rest D4_Stim48hr)
python3 interaction_mixed_model_extract.py \
  --data        "$HOME/projects/codeg_atlas/data" \
  --extract-dir "$HOME/projects/codeg_atlas/scripts" \
  --edges       "$HOME/projects/codeg_atlas/census_master_edges.csv.gz" \
  --shard       "${SHARDS[$SLURM_ARRAY_TASK_ID]}" \
  --out-dir     "$HOME/projects/codeg_atlas/work/interaction_mm"
