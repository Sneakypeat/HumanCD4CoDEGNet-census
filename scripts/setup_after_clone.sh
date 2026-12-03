#!/bin/bash
# Optional. Mark the frozen Figure 4 production bundle read-only (directory 0550,
# files 0440), the modes it had on the cluster. Git stores only the executable
# bit, so a fresh clone gets 0755/0644.
#
# scripts/figure4.py no longer checks these modes (see its header), so Figure 4
# builds without this step; it only protects the bundle from accidental edits.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
STAGE="$ROOT/data/response_shape/production_v5_1"

if [ -d "$STAGE" ]; then
  chmod 0440 "$STAGE"/* 2>/dev/null || true
  chmod 0550 "$STAGE"
  echo "restored 0550/0440 on $STAGE"
else
  echo "note: $STAGE not present; skipping" >&2
fi
