#!/usr/bin/env python3
"""MW128: quaternionic Barnes-Wall frame and a Construction-D lower bound for min(L*).

The translations t -> t+b generate an extraspecial group E = 2^{1+12} (centre = <-1>) commuting with O = End(E0)
(units and phi = pi).  A totally singular 5-space A gives commuting involutions; their 32 common eigenspaces V_chi
are 4-dimensional (one quaternionic line each) and pairwise orthogonal.  For v in L*, p_chi = P_chi v lies in
Lam_chi = P_chi(L*) ~ O (rank-1 O-module).  If v has minimal pi-valuation j over its coordinates, its residues give a
nonzero word of the F4-code D_j, so  |v|^2 >= min(Lam) * 2^j * d(D_j)  (rigorous; nrd of a pi-valuation-j
element of O is >= 2^j).  The deepest level is handled by the exact minimum of K_chi = L* cap V_chi.
Writes results/mw128_frame.json."""
import sys, os, json, time, itertools
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.core import pari
import numpy as np
pari.allocatemem(3 * 10 ** 9)
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
G = pari(json.load(open(R + "/results/mw128_gram.json"))["G"])
M = {k: pari(v) for k, v in json.load(open(R + "/results/mw128_gens.json")).items()}
I = pari.matid(128); Tm = pari.mattranspose; Gi = G ** -1
T = [M["tr%d" % i] for i in range(12)]
# symplectic (commutator) form S and quadratic form Q (square of the lift = (-1)^Q)
S = [[0 if T[i]*T[j] == T[j]*T[i] else 1 for j in range(12)] for i in range(12)]
Q0 = [0 if T[i]*T[i] == I else 1 for i in range(12)]
bits = lambda a: [i for i in range(12) if a >> i & 1]
def Sf(a, b): return sum(S[i][j] for i in bits(a) for j in bits(b)) % 2
def Qf(a):
    q, acc = 0, 0
    for i in bits(a): q = (q + Q0[i] + Sf(acc, 1 << i)) % 2; acc |= 1 << i
    return q
print("rank of commutator form:", pari.matrank(pari.Mod(pari.matrix(12, 12, [x for r in S for x in r]), 2)), flush=True)
# Arf invariant: number of singular vectors
ns = sum(1 for a in range(4096) if Qf(a) == 0)
print("singular vectors: %d  (plus type 2080, minus type 2016)" % ns, flush=True)
# greedy totally singular 5-space
basis = []
span = [0]
for a in range(1, 4096):
    if Qf(a) == 0 and all(Sf(a, b) == 0 for b in basis) and a not in span:
        basis.append(a); span = span + [s ^ a for s in span]
        if len(basis) == 5: break
print("totally singular basis:", basis, flush=True)
def lift(a):
    X = I
    for i in bits(a): X = X * T[i]
    return X
Lf = [lift(a) for a in basis]
assert all(X * X == I for X in Lf) and all(X * Y == Y * X for X in Lf for Y in Lf)
els = {}
for s in range(32):
    X = I
    for i in range(5):
        if s >> i & 1: X = X * Lf[i]
    els[s] = X
pi = M["phi"]
out = {"basis": basis}
P = {}
for chi in range(32):
    P[chi] = sum(((-1) ** bin(chi & s).count("1")) * els[s] for s in range(32)) / 32
print("projectors built", flush=True)
# Lam_chi = P_chi L*, as Z-basis (128 x 4) in L-coordinates; K_chi = L* cap V_chi
LAM, KK, PI = {}, {}, {}
for chi in range(32):
    X = P[chi] * Gi; d = pari.denominator(X); H = pari.mathnf(X * d) / d
    assert len(H) == 4, len(H)
    LAM[chi] = H
    Ky = pari.matkerint((P[chi] - I) * Gi * pari.denominator((P[chi] - I) * Gi)); KK[chi] = Gi * Ky
    # pi on Lam_chi in its basis
    PI[chi] = pari.matsolve(H, pi * H)
    assert pari.denominator(PI[chi]) == 1
c0 = LAM[0]; Gl = Tm(c0) * G * c0; Gk = Tm(KK[0]) * G * KK[0]
idx = pari.matdet(pari.matsolve(c0, KK[0]))
print("Lam: Gram", Gl, " min", pari.qfminim(Gl * pari.denominator(Gl), None, 0, 2)[1] / pari.denominator(Gl), flush=True)
print("K = L* cap V_chi: [Lam:K] =", idx, " min K =", pari.qfminim(Gk * pari.denominator(Gk), None, 0, 2)[1] / pari.denominator(Gk), flush=True)
r = int(pari.valuation(idx, 2)) // 2
print("K = pi^%d Lam ?" % r, pari.matdet(pari.matsolve(c0 * PI[0] ** r, KK[0])) in (1, -1) and pari.denominator(pari.matsolve(c0 * PI[0] ** r, KK[0])) == 1, "; det Lam =", pari.matdet(Gl), flush=True)
mins = [pari.qfminim((Tm(LAM[c]) * G * LAM[c]) * 4, None, 0, 2)[1] / 4 for c in range(32)]
print("min Lam_chi over chi:", sorted(set(str(m) for m in mins)), flush=True)
out.update({"Lam_gram": str(Gl), "index_Lam_K": str(idx), "r": r})
# coordinates of L* basis vectors: C[chi] = coords of P_chi (Gi e_i) in LAM[chi]  (4 x 128 integer)
C = {chi: pari.matsolve(LAM[chi], P[chi] * Gi) for chi in range(32)}
assert all(pari.denominator(C[c]) == 1 for c in range(32))
json.dump(out, open(R + "/results/mw128_frame.json", "w"))
# levels: L*_j = { y : C[chi] y in PI^j Z^4 for all chi };  D_j = image in (pi^j Lam / pi^{j+1} Lam)^32
def level_lattice(j):
    rows = []
    for chi in range(32):
        A = pari.matsolve(PI[chi] ** j, C[chi]) if j else C[chi]     # coords w.r.t. pi^j Lam (rational)
        rows.append(A)
    Big = pari.matconcat(pari.matrix(32, 1, rows)); d = pari.denominator(Big)
    if d == 1: return pari.matid(128)
    # y with Big*y integral
    MM = pari.matconcat([pari.matid(128), Tm(Big)]); dd = pari.denominator(MM)
    return Tm(pari.mathnf(MM * dd) / dd) ** -1
res = []
for j in range(0, r + 1):
    t0 = time.time()
    Y = level_lattice(j)                      # basis of L*_j (in L*-coordinates y)
    # residues mod pi: coords w.r.t. pi^j Lam, reduced mod PI (Z^4 / PI Z^4 ~ F2^2)
    cols = []
    for chi in range(32):
        A = (pari.matsolve(PI[chi] ** j, C[chi]) if j else C[chi]) * Y
        # map Z^4 -> Z^4/PI Z^4: use Smith form of PI
        cols.append(A)
    # F2-code: for each chi, quotient Z^4/PI Z^4 via HNF/SNF
    words = []
    for chi in range(32):
        D, U, V = pari.matsnf(PI[chi], 1)          # U*PI*V = D
        Dd = [int(D[i, i]) for i in range(4)]
        Z = U * cols[chi]
        sel = [i for i in range(4) if Dd[i] % 2 == 0 and Dd[i] != 1]
        assert all(Dd[i] in (1, 2) for i in range(4)), Dd
        words.append([[int(Z[i, k]) % 2 for k in range(len(Y))] for i in range(4) if Dd[i] == 2])
    gen = np.array([[w[b][k] for w in words for b in range(len(w))] for k in range(len(Y))], dtype=np.uint8)  # rows = generators (length 64 bits)
    # row-reduce over F2
    gm = gen.copy(); rk = 0; piv = []
    for col in range(gm.shape[1]):
        p = next((i for i in range(rk, gm.shape[0]) if gm[i, col]), None)
        if p is None: continue
        gm[[rk, p]] = gm[[p, rk]]
        for i in range(gm.shape[0]):
            if i != rk and gm[i, col]: gm[i] ^= gm[rk]
        rk += 1
    gm = gm[:rk]
    res.append({"j": j, "dimF2": rk})
    print("level %d: code D_%d has F2-dimension %d (F4-dim %.1f)  (%.0fs)" % (j, j, rk, rk / 2, time.time() - t0), flush=True)
    np.save("/tmp/claude-0/s/163932664219/scratchpad/D_%d.npy" % j, gm)
out["levels"] = res
json.dump(out, open(R + "/results/mw128_frame.json", "w"))
