#!/usr/bin/env python3
"""Transport the automorphisms of g72sub_auts.py to the basis of results/gamma72_structure.json and verify them exactly:
g72 = (BU)^-1 (g1 (x) g2) (BU) must be integral with g^T G g = G.  Writes results/g72sub_generators.json (generators
of H = (2 x L2(7)) o SL2(25) . 2, order 5241600) and a GAP data file in the scratch directory."""
import sys, os, json
import numpy as np
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2 * 10**9, silent=True)
SCR = "/tmp/claude-0/s/163932664219/scratchpad/agentG"
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
T = json.load(open(os.path.join(SCR, "g72_tensor.json"))); Au = json.load(open(os.path.join(SCR, "g72_auts.json")))
D = json.load(open(os.path.join(ROOT, "results", "gamma72_structure.json")))
pm = lambda M: pari.matrix(len(M), len(M[0]), [int(c) for r in M for c in r])
tol = lambda M: [[int(M[i, j]) for j in range(len(M))] for i in range(len(M))]
BU = pm(T["BU"]); BUi = BU ** -1; G72 = pm(D["G"]); Z72 = pm(D["Z"])
def lift(g1, g2):
    k = pm(np.kron(np.array(g1, dtype=object), np.array(g2, dtype=object)).tolist())
    g = BUi * k * BU
    assert pari.denominator(g) == 1, "not integral"
    assert pari.mattranspose(g) * G72 * g == G72, "not an isometry"
    return g
I6 = np.eye(6, dtype=int).tolist(); I24 = np.eye(24, dtype=int).tolist()
# small generating set of the Z[alpha]-linear Barnes group (order 336): greedy
lin = [np.array(x, dtype=np.int64) for x in Au["barnes_lin"]]
def closure(gens):
    e = {np.eye(6, dtype=np.int64).tobytes(): np.eye(6, dtype=np.int64)}; fr = list(e.values())
    while fr:
        nf = []
        for x in fr:
            for g in gens:
                y = x @ g; k = y.tobytes()
                if k not in e: e[k] = y; nf.append(y)
        fr = nf
    return len(e)
bg = []; 
import random; random.seed(3)
while closure(bg) < 336:
    c = random.choice(lin)
    if closure(bg + [c]) > closure(bg): bg.append(c)
print("Barnes generators:", len(bg))
gens = {"barnes": [tol(lift(b.tolist(), I24)) for b in bg], "leech": [tol(lift(I6, l)) for l in Au["leech_lin"]],
        "anti": [tol(lift(Au["barnes_anti"][0], Au["leech_anti"][0]))]}
assert pm(gens["leech"][-1]) == Z72, "last Leech generator should be the stored Z"
print("all generators integral isometries of Gamma72: barnes %d, leech %d (the last is Z of order 13), antilinear %d" % tuple(len(gens[k]) for k in ("barnes", "leech", "anti")))
json.dump(gens, open(os.path.join(ROOT, "results", "g72sub_generators.json"), "w"), separators=(",", ":"))
with open(os.path.join(SCR, "g72_data.g"), "w") as f:
    w = lambda name, obj: f.write("%s := %s;\n" % (name, json.dumps(obj)))
    w("BarnesGens", [b.tolist() for b in bg]); w("LeechGens", Au["leech_lin"]); w("BarnesAnti", Au["barnes_anti"][0]); w("LeechAnti", Au["leech_anti"][0])
    w("BUmat", T["BU"]); w("G72", D["G"]); w("Pb", T["Pb"]); w("GLeech", T["G"]); w("JLeech", T["J"]); w("JBarnes", T["JPb"])
print("written")
