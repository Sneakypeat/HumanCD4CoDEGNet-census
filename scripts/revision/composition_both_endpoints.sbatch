#!/bin/bash
#SBATCH --job-name=comp_both_ends
#SBATCH --partition=shortq
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
# A01 (full R1 audit): signed Shapley components at BOTH reversal endpoints.
# Reads the July all-guide Shapley bundles (one ~6.8 GB array resident at a time, then only the
# 4,313 usable relevant unit rows are kept) and writes a per-edge table of 83,415 rows.
# No per-cell H5AD is opened. Inputs are sha256-pinned inside the script.
#
# Stage beside this file in $HOME/projects/codeg_atlas/revision_f3/:
#   composition_both_endpoints.py, build_composition_edge_table.py (published builder, sha 1c36c235)
# Submit from that directory:  sbatch composition_both_endpoints.sbatch
set -euo pipefail
cd "$HOME/projects/codeg_atlas/revision_f3"
module load anaconda3 >/dev/null 2>&1 || true
mkdir -p logs
export PYTHONUNBUFFERED=1
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-2}

ROOT=$HOME/projects/codeg_atlas
WORK=$ROOT/work
OUT=$ROOT/revision_f3/composition_both_endpoints
mkdir -p "$OUT"

python3 composition_both_endpoints.py extract \
  --scope               "$ROOT/inputs/fig3_composition_v2_20260814/kinetics_8hr_edges.csv.gz" \
  --real-units          "$WORK/atlas_decomposition_units.csv.gz" \
  --real-arrays         "$WORK/atlas_decomposition.npz" \
  --zeroinfo-units      "$WORK/atlas_zeroinfo_units.csv.gz" \
  --zeroinfo-arrays     "$WORK/atlas_zeroinfo.npz" \
  --published-all-edges "$WORK/fig3_composition_v2_20260814/atlas_edge_composition_v2_all_edges.csv.gz" \
  --builder             "$ROOT/revision_f3/build_composition_edge_table.py" \
  --out-table           "$OUT/composition_both_endpoints_edges.csv.gz" \
  --out-report          "$OUT/composition_both_endpoints_extract.json"

cd "$OUT"
md5sum composition_both_endpoints_edges.csv.gz composition_both_endpoints_extract.json > md5.txt
echo "COMPOSITION_BOTH_ENDPOINTS_COMPLETE $OUT"
