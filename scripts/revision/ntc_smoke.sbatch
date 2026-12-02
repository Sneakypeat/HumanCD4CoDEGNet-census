#!/bin/bash
#SBATCH --job-name=ntc_smoke
#SBATCH --partition=shortq
#SBATCH --cpus-per-task=8
#SBATCH --mem=200G
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
cd $HOME/projects/codeg_atlas
python scripts/ntc_sham_null.py \
  --work $HOME/projects/codeg_atlas/work \
  --out  $HOME/projects/codeg_atlas/work/ntc_sham_null_SMOKE.json \
  --max-real 200
