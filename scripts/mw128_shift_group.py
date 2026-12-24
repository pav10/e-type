#!/usr/bin/env python3
"""MW128: the translation automorphisms tau_b (b = z^i, i = 0..11) as isometries of L: orders, squares, and the
commutation table (tau_a tau_b = +- tau_b tau_a ?).  Saves the matrices (lattice coordinates) for reuse.
Writes results/mw128_shift_group.json (+ matrices in the file given as argv[1], default results/mw128_shift_mats.json)."""
import sys, os, json, time, random
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
import cypari2
pari = cypari2.Pari(); pari.allocatemem(6 * 10 ** 9)
pari('read("%s/gp/mw128.gp")' % R)
src = open(R + "/scripts/mw128_ct32_depth.py").read()
exec(src[src.index("NP, seed = 220, 0"):src.index("# validate the gcd pairing")])
out = sys.argv[1] if len(sys.argv) > 1 else R + "/results/mw128_shift_mats.json"
pari("Tof(f) = { my(U = matrix(128, 128)); for (i = 1, 128, my(P = f(PTS[ix[i]])); U[, i] = Gi * BBt * vector(128, k, pair(P, PTS[ix[k]]))~); U * BB }")
pari("TS = vector(12, i, Tof(P -> aut_shift(P, z^(i - 1))))"); print("matrices done", flush=True)
I = "matid(128)"; res = {"square": [], "commutator": []}
def cls(expr):
    for nm, m in (("1", I), ("-1", "-" + I)):
        if int(pari("%s == %s" % (expr, m))): return nm
    return "other"
for i in range(1, 13): res["square"].append(cls("TS[%d]^2" % i))
for i in range(1, 13): res["commutator"].append([cls("TS[%d] * TS[%d] * TS[%d]^-1 * TS[%d]^-1" % (i, j, i, j)) for j in range(1, 13)])
print("squares:", res["square"]); [print(" ".join("%5s" % x for x in r)) for r in res["commutator"]]
json.dump(res, open(R + "/results/mw128_shift_group.json", "w"), indent=1)
json.dump([str(pari("TS[%d]" % i)) for i in range(1, 13)], open(out, "w"))
