#!/bin/bash
#SBATCH --job-name=panel_rerun
#SBATCH --partition=mediumq
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# R2.3 activation-axis Methods: re-run the July panel builder, unchanged, on the restored raw
# atlas, and check that it reproduces the 5,793-gene activation-state panel byte for byte.
# The builder that produced the panel (job 395235, 2026-07-17) is the cluster copy
# scripts/atlas_state_panel.py; the census it excluded is the July 8 h-scope census.
# Nothing is overwritten: outputs go to work/revision_panel_rerun/.
set -euo pipefail
cd "$HOME/projects/codeg_atlas"
module load anaconda3 >/dev/null 2>&1 || true
BUILDER=scripts/atlas_state_panel.py
CENSUS=inputs/kinetics_8hr_edges.csv.gz
OUT=work/revision_panel_rerun
mkdir -p "$OUT" logs
[ "$(md5sum "$BUILDER" | cut -d' ' -f1)" = e1f49238da3258e7c1b04a9c39526d36 ] || { echo "builder md5 changed"; exit 1; }
[ "$(sha256sum "$CENSUS" | cut -d' ' -f1)" = b2c0fc1bf9dd0e8df7ea46073da87ecf1925ae7ec07d2391d959f1f2b65ed969 ] || { echo "census sha changed"; exit 1; }
python3 "$BUILDER" \
  --rest   data/D1_Rest.assigned_guide.h5ad \
  --stim   data/D1_Stim48hr.assigned_guide.h5ad \
  --shards data/D*.assigned_guide.h5ad \
  --census "$CENSUS" \
  --h5mu   "$HOME/projects/codeg_donorsplit/data/GWCD4i.DE_stats.by_guide.h5mu" \
           "$HOME/projects/codeg_donorsplit/data/GWCD4i.DE_stats.by_donors.h5mu" \
  --out       "$OUT/atlas_state_panel.json" \
  --panel-out "$OUT/atlas_state_panel.txt"
echo "rerun panel md5:    $(md5sum "$OUT/atlas_state_panel.txt" | cut -d' ' -f1)"
echo "original panel md5: $(md5sum work/atlas_state_panel.txt | cut -d' ' -f1)"
cmp "$OUT/atlas_state_panel.txt" work/atlas_state_panel.txt && echo "PANEL REPRODUCED BYTE FOR BYTE"
