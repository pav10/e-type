#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B conductor172/verify172.py
python3 -B reference/class_numbers.py
python3 -B conductor129/verify129.py
