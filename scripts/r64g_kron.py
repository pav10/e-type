#!/usr/bin/env python3
"""r64g: tensor product M1 (x) M2 of two base G-lattices (gap/glattice2.g output, End Q each) as a lattice for G1 x G2;
writes agentR/lat/T_<tag>.json (column convention) and the GAP input <tag>_loc_in.g for gap/r64g_local.g.
usage: r64g_kron.py tag base1 base2"""
import sys, json
import numpy as np
LAT = "/tmp/claude-0/s/163932664219/scratchpad/agentR/lat/"
tag, b1, b2 = sys.argv[1:4]
ld = lambda nm: json.loads(open(LAT + nm + ".json").read().replace("\\\n", "").replace("\n", ""))
D1, D2 = ld(b1), ld(b2)
T = lambda M: [list(r) for r in zip(*M)]
G1, G2 = np.array(D1["gram"], dtype=object), np.array(D2["gram"], dtype=object)
I1, I2 = np.identity(len(G1), dtype=object), np.identity(len(G2), dtype=object)
kr = lambda A, B: np.kron(np.array(A, dtype=object), np.array(B, dtype=object))
gram = kr(G1, G2)
gens = [kr(T(g), I2) for g in D1["gens"]] + [kr(I1, T(g)) for g in D2["gens"]]
for g in gens: assert (g.T.dot(gram).dot(g) == gram).all()
from math import gcd
from functools import reduce
c = reduce(gcd, [int(x) for x in gram.flatten()])
out = {"tag": tag, "rank": len(gram), "gram": [[int(x) // c for x in r] for r in gram], "gens": [[[int(x) for x in r] for r in g] for g in gens], "Z": []}
json.dump(out, open(LAT + "T_%s.json" % tag, "w"))
js = lambda M: json.dumps(M).replace(" ", "")
open(LAT + "%s_loc_in.g" % tag, "w").write('DATA := rec(gens := [%s], primes := [2,3,5,17], out := "%s", maxlat := 3000);\n' % (
    ",".join(js(T(g)) for g in out["gens"]), LAT + "%s_loc.json" % tag))
print("rank", len(gram), "content", c)
