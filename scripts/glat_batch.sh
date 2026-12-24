#!/bin/bash
# Build the G-lattices of gap/deg72_groups.g and scan their twist families.  usage: scripts/glat_batch.sh name [name ...]
cd "$(dirname "$0")/.."
for w in "$@"; do
  timeout 3600 gap -q -c "WHICH := \"$w\";" gap/deg72_groups.g 2>&1 | grep "^#"
  for f in results/glat_${w}_*.json; do
    case "$f" in *_prep.json|*_family.json) continue;; esac
    [ -f "$f" ] || continue
    nm=$(basename "$f" .json); nm=${nm#glat_}
    timeout 5400 python3 scripts/glat_family.py "$nm" 120 30 4 2>&1 | grep -v "PARI stack"
  done
done
