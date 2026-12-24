#!/usr/bin/env python3
"""Explicit automorphisms of Gamma72 = Barnes (x)_{Z[alpha]} Leech.
 (1) Barnes: PARI qfauto, all 672 elements; the 336 commuting with alpha are Z[alpha]-linear, the others antilinear.
 (2) Leech with its Z[alpha]-structure J: PARI qfauto on the pair (G, G(2J-1)) gives the Z[alpha]-linear isometries
     (order 15600 = |SL2(25)|); qfisom from (G, A) to (G, -A) gives an antilinear one.  All checked exactly here.
 (3) the transport to the 72-dimensional basis and the exact check g^T G g = G are done in g72sub_export.py.
Output: scratch g72_auts.json  {"barnes_lin": [...], "barnes_anti": [...], "leech_lin": [...], "leech_anti": [...]}
(matrices as lists of rows acting on column vectors)."""
import sys, os, json, random
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import cypari2
pari = cypari2.Pari(); pari.allocatemem(4 * 10**9, silent=True)
SCR = "/tmp/claude-0/s/163932664219/scratchpad/agentG"
T = json.load(open(os.path.join(SCR, "g72_tensor.json")))
A = lambda k: np.array(T[k], dtype=object)
Pb, JPb, G, J, Z = (np.array(T[k], dtype=np.int64) for k in ("Pb", "JPb", "G", "J", "Z"))
def pm(M): return pari.matrix(len(M), len(M[0]), [int(c) for r in M for c in r])
def fromp(M): n = len(M); return np.array([[int(M[i, j]) for j in range(n)] for i in range(n)], dtype=np.int64)
# ---- Barnes
au = pari.qfauto(pm(Pb)); gens = [fromp(g) for g in au[1]]
elts = {np.eye(6, dtype=np.int64).tobytes(): np.eye(6, dtype=np.int64)}; fr = list(elts.values())
while fr:
    nf = []
    for x in fr:
        for g in gens:
            y = x @ g; k = y.tobytes()
            if k not in elts: elts[k] = y; nf.append(y)
    fr = nf
print("Aut_Z(Barnes) order", len(elts), "(qfauto says %s)" % au[0])
lin = [x for x in elts.values() if (x @ JPb == JPb @ x).all()]
anti = [x for x in elts.values() if (x @ JPb == (np.eye(6, dtype=np.int64) - JPb) @ x).all()]
print("Z[alpha]-linear:", len(lin), " antilinear:", len(anti))
# ---- Leech: PARI qfauto / qfisom accept the pair (G, A) with A = G(2J - 1) antisymmetric (results are checked exactly)
def chk(g, antil):
    Jx = (np.eye(24, dtype=np.int64) - J) if antil else J
    return (g.T @ G @ g == G).all() and (g @ J == Jx @ g).all()
Am = G @ (2 * J - np.eye(24, dtype=np.int64)); assert (Am == -Am.T).all()
au = pari.qfauto(pari.concat([pm(G)], [pm(Am)]))
print("Aut of the Hermitian Leech structure: order", au[0])
assert int(au[0]) == 15600
ll = [fromp(g) for g in au[1]] + [Z]
assert all(chk(g, False) for g in ll)
iso = pari.qfisom(pari.concat([pm(G)], [pm(Am)]), pari.concat([pm(G)], [pm(-Am)]))
la = []
if iso:
    s_ = fromp(iso)
    for g in (s_, np.array(pm(s_) ** -1 and [[int((pm(s_) ** -1)[i, j]) for j in range(24)] for i in range(24)], dtype=np.int64)):
        if chk(g, True): la.append(g); break
print("antilinear isometry of Leech found:", len(la) > 0)
out = {"barnes_lin": [x.tolist() for x in lin], "barnes_anti": [x.tolist() for x in anti], "leech_lin": [g.tolist() for g in ll], "leech_anti": [g.tolist() for g in la]}
json.dump(out, open(os.path.join(SCR, "g72_auts.json"), "w"))
print({k: len(v) for k, v in out.items()})
