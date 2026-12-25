#!/usr/bin/env python3
"""r64g: one base lattice (gap/glattice2.g output, End Q) -> agentR/lat/T_<tag>.json + GAP input for gap/r64g_local.g.
usage: r64g_single.py tag base primes(comma)"""
import sys, json
from math import gcd
from functools import reduce
LAT = "/tmp/claude-0/s/163932664219/scratchpad/agentR/lat/"
tag, b, pr = sys.argv[1], sys.argv[2], sys.argv[3]
D = json.loads(open(LAT + b + ".json").read().replace("\\\n", "").replace("\n", ""))
T = lambda M: [list(r) for r in zip(*M)]
c = reduce(gcd, [x for r in D["gram"] for x in r])
out = {"tag": tag, "rank": D["rank"], "gram": [[x // c for x in r] for r in D["gram"]], "gens": [T(g) for g in D["gens"]], "Z": []}
json.dump(out, open(LAT + "T_%s.json" % tag, "w"))
js = lambda M: json.dumps(M).replace(" ", "")
open(LAT + "%s_loc_in.g" % tag, "w").write('DATA := rec(gens := [%s], primes := [%s], out := "%s", maxlat := 3000);\n' % (
    ",".join(js(g) for g in D["gens"]), pr, LAT + "%s_loc.json" % tag))
