#!/usr/bin/env python3
"""BKZ on brick_i (x) Leech_j (field from env D, default 43; raw orders); prints the shortest vector found and its tensor rank.
usage: bkz_pair.py brick leech [block]"""
import sys, os, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.search import *
FIELDS = {43: (11, 1), 20: (5, 0), 24: (6, 0), 19: (5, 1)}
DD = int(os.environ.get("D", 43)); K = FIELDS[DD]
i, j = int(sys.argv[1]), int(sys.argv[2]); block = int(sys.argv[3]) if len(sys.argv) > 3 else 40
B = json.load(open(os.path.join(RES, "bricks_d%d_m4.json" % DD)))[i]; P = load("leech_d%d.json" % DD)[j]
G, J = tensor_OK(pari(B["G"]), pari(B["J"]), P["G"], P["J"], K)
nr, x = bkz_shortest(G, block=block, target=8, input_coords=True)
print("brick %d (x) Leech %d: shortest found %d" % (i, j, nr), flush=True)
if nr <= 8:
    json.dump({"brick": i, "leech": j, "norm": int(nr), "x": [int(e) for e in x]},
              open(os.path.join(RES, "bkz_d%d_%d_%d.json" % (DD, i, j)), "w"))
