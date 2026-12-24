#!/bin/sh
# One-time setup: Python deps + fplll BKZ strategies (not shipped in the fpylll wheel).
set -e
pip install cypari2 fpylll numpy
mkdir -p data
[ -s data/fplll_default_strategies.json ] || curl -sSL -o data/fplll_default_strategies.json \
  https://raw.githubusercontent.com/fplll/fplll/master/strategies/default.json
echo "ok"

# GAP with the character table library (rank-72 group screen, PLAN 8.24); needs root
# apt-get install -y --no-install-recommends gap-core gap-libs gap-character-tables gap-atlasrep gap-table-of-marks gap-gapdoc gap-io gap-primgrp gap-smallgrp gap-transgrp
