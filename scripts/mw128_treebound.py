#!/usr/bin/env python3
"""Rigorous recursive lower bound for min(X), X = MW128 (L) or its dual (L*), in a quaternionic Barnes-Wall frame.

Frame: 32 orthogonal 4-dim eigenspaces V_chi (chi in F2^5) of a totally singular 2^5 inside the extraspecial
translation group 2^{1+12} (see mw128_frame.py).  For T subset S of coordinates let Z(T,S) = p_T(X cap V_S) and
z(T,S) a lower bound for its minimum.  Splitting T = H u H' (binary tree on the bits of chi):
    z(T,S) >= min( z(H, S\\H'), z(H', S\\H), z(H,S) + z(H',S) )
(the three cases: v_H' = 0, v_H = 0, both nonzero).  Leaves: exact minima of the rank-4 lattices p_chi(X cap V_S).
Every step is exact integer linear algebra, so the final number is a proof of min X >= bound.
usage: mw128_treebound.py L|Ldual [bit order, e.g. 43210] [frame seed] [k0] [cap]
  k0: nodes with 2^k0 coordinates are solved exactly (Fincke-Pohst, capped at cap) instead of recursing.
  The bound is then min(cap, ...): still rigorous."""
import sys, os, json, time, functools, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.core import pari
pari.allocatemem(3 * 10 ** 9)
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
which = sys.argv[1]; order = [int(c) for c in (sys.argv[2] if len(sys.argv) > 2 else "43210")]
fseed = int(sys.argv[3]) if len(sys.argv) > 3 else 0
K0 = int(sys.argv[4]) if len(sys.argv) > 4 else 0
CAP = pari(sys.argv[5]) if len(sys.argv) > 5 else None
G = pari(json.load(open(R + "/results/mw128_gram.json"))["G"])
M = {k: pari(v) for k, v in json.load(open(R + "/results/mw128_gens.json")).items()}
I = pari.matid(128); Tm = pari.mattranspose; Gi = G ** -1
B = I if which == "L" else Gi            # basis of X in L-coordinates
T = [M["tr%d" % i] for i in range(12)]
S2 = [[0 if T[i]*T[j] == T[j]*T[i] else 1 for j in range(12)] for i in range(12)]
Q0 = [0 if T[i]*T[i] == I else 1 for i in range(12)]
bits = lambda a: [i for i in range(12) if a >> i & 1]
Sf = lambda a, b: sum(S2[i][j] for i in bits(a) for j in bits(b)) % 2
def Qf(a):
    q, acc = 0, 0
    for i in bits(a): q = (q + Q0[i] + Sf(acc, 1 << i)) % 2; acc |= 1 << i
    return q
rng = random.Random(fseed); cand = list(range(1, 4096))
if fseed: rng.shuffle(cand)
basis, span = [], [0]
for a in cand:
    if Qf(a) == 0 and all(Sf(a, b) == 0 for b in basis) and a not in span:
        basis.append(a); span = span + [s ^ a for s in span]
        if len(basis) == 5: break
def lift(a):
    X = I
    for i in bits(a): X = X * T[i]
    return X
Lf = [lift(a) for a in basis]
els = {}
for s in range(32):
    X = I
    for i in range(5):
        if s >> i & 1: X = X * Lf[i]
    els[s] = X
P = {chi: sum(((-1) ** bin(chi & s).count("1")) * els[s] for s in range(32)) / 32 for chi in range(32)}
print("%s: frame %s, bit order %s" % (which, basis, order), flush=True)
t0 = time.time()
@functools.lru_cache(maxsize=None)
def inter(Smask):                       # basis of X cap V_S (L-coordinates)
    PS = sum((P[c] for c in range(32) if Smask >> c & 1), 0 * I)
    A = (I - PS) * B; A = A * pari.denominator(A)
    return B * pari.matkerint(A)
@functools.lru_cache(maxsize=None)
def leaf(chi, Smask):
    Y = P[chi] * inter(Smask); d = pari.denominator(Y); H = pari.mathnf(Y * d) / d
    Gm = Tm(H) * G * H; dn = pari.denominator(Gm)
    return pari.qfminim(Gm * dn, None, 0, 2)[1] / dn
@functools.lru_cache(maxsize=None)
def exact(cs, Smask):                  # min(CAP, min of p_T(X cap V_S)), exact
    t1 = time.time()
    PT = sum((P[c] for c in cs), 0 * I)
    Y = PT * inter(Smask); d = pari.denominator(Y); H = pari.mathnf(Y * d) / d
    Gm = Tm(H) * G * H; dn = pari.denominator(Gm); Gz = Gm * dn
    U = pari.qflllgram(Gz, 1); Gz = Tm(U) * Gz * U
    r = pari.qfminim(Gz, CAP * dn - 1, 1, 2)
    m = CAP if int(r[0]) == 0 else pari.qfminim(Gz, None, 0, 2)[1] / dn
    print("  exact: |T| = %d, |S| = %d, rank %d: min %s  (%.0fs)" % (len(cs), bin(Smask).count("1"), len(H), m, time.time() - t1), flush=True)
    return m
# tree: node = tuple of fixed (bit, value) pairs along 'order'
def members(node):
    return [c for c in range(32) if all((c >> b & 1) == v for b, v in node)]
def mask(cs): return sum(1 << c for c in cs)
@functools.lru_cache(maxsize=None)
def z(node, Smask):
    cs = members(node)
    if len(cs) == 1: return leaf(cs[0], Smask)
    if K0 and len(cs) == 2 ** K0: return exact(tuple(cs), Smask)
    b = order[len(node)]
    H, H2 = node + ((b, 0),), node + ((b, 1),)
    mH, mH2 = mask(members(H)), mask(members(H2))
    return min(z(H, Smask & ~mH2), z(H2, Smask & ~mH), z(H, Smask) + z(H2, Smask))
res = z((), (1 << 32) - 1)
print("RIGOROUS: min(%s) >= %s   [%d leaf lattices, %d intersections, %.0fs]" % (which, res, leaf.cache_info().currsize, inter.cache_info().currsize, time.time() - t0), flush=True)
os.makedirs(R + "/results", exist_ok=True)
fn = R + "/results/mw128_treebound.json"
data = json.load(open(fn)) if os.path.exists(fn) else []
data.append({"lattice": which, "frame": basis, "order": order, "bound": str(res)})
json.dump(data, open(fn, "w"), indent=1)
