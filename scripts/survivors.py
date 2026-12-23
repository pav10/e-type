#!/usr/bin/env python3
"""(Field from env D = 20, 24, 43, 19; default 20.)  Map the BKZ survivors SURVIVOR_rank96_d<D>_<Zmin>_<kiss>_<parity>_<brick>_<i>.json (i = index after
rank96_tensor.py's random.seed(0) shuffle of results/leech_d<D>.json) to raw Leech indices, and check that
tensor_OK(brick, Leech[raw]) reproduces the stored 96 x 96 Gram.  Prints  brick: raw indices."""
import sys, os, json, glob, re, random, collections
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.search import *
FIELDS = {43: (11, 1), 20: (5, 0), 24: (6, 0), 19: (5, 1)}
DD = int(os.environ.get("D", 20)); K = FIELDS[DD]
leech = load("leech_d%d.json" % DD); bricks = json.load(open(os.path.join(RES, "bricks_d%d_m4.json" % DD)))
perm = list(range(len(leech))); random.seed(0); random.shuffle(perm)
res = collections.defaultdict(list)
for f in sorted(glob.glob(os.path.join(RES, "SURVIVOR_rank96_d%d_*.json" % DD))):
    b, i = map(int, re.findall(r"_(\d+)_(\d+)\.json$", f)[0])
    S = load(os.path.basename(f))[0]
    G, J = tensor_OK(pari(bricks[b]["G"]), pari(bricks[b]["J"]), leech[perm[i]]["G"], leech[perm[i]]["J"], K)
    assert G == S["G"], f
    res[b].append(perm[i])
for b in sorted(res): print("%d: %s" % (b, ",".join(map(str, sorted(res[b])))))
