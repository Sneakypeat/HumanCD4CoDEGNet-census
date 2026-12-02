#!/bin/bash
#SBATCH --job-name=alt_norm
#SBATCH --partition=mediumq
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# B8 alternative normalisation (R2 concern 4, R3 major 5), on the verified raw atlas.
# Reads only the rows it needs: ~80k control cells and the cells of ~37 regulators per shard,
# from uncompressed CSR, so the 1.13 TB is never streamed in full.
set -euo pipefail
cd "$HOME/projects/codeg_atlas"
module load anaconda3 >/dev/null 2>&1 || true
mkdir -p logs
python3 alt_normalisation.py \
  --data        "$HOME/projects/codeg_atlas/data" \
  --extract-dir "$HOME/projects/codeg_atlas/scripts" \
  --edges       "$HOME/projects/codeg_atlas/census_master_edges.csv.gz" \
  --enrichment  "$HOME/projects/codeg_atlas/per_regulator_enrichment_all.csv" \
  --ensg-map    "$HOME/projects/codeg_atlas/regulator_ensg_map.csv" \
  --out         "$HOME/projects/codeg_atlas/work/alt_normalisation.json" \
  --pass1-cache "$HOME/projects/codeg_atlas/work/alt_norm_pass1.npz"
