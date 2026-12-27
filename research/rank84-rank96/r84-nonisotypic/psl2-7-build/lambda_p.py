"""Stage 2 of PLAN 8.45: the lattice Lambda_P = Z S . F inside L, from an operator datum (y, T) on K = Coxeter-Todd.

S = PSL2(7) on P^1(F_7) (points 0..6, 7 = infinity); P = <x -> x+1>, y: x -> 2x, w: x -> -1/x (w y w = y^-1).
F = L^P = sqrt(7) K.  For cosets gP, g'P put h = g^-1 g'.  Then (g f, g' f') = (f, h f') and
  h in P y^i P (h fixes infinity):  (f, y^i f')       = 7 f^T G Y^i f'
  h in P y^i w P:                    (f, y^i w f')     = (y^-i f, pi_F w f') = f^T (Y^-i)^T G T f'
(column convention; Y^3 = 1, Y T Y = T, G T symmetric, T = 7 pi_F w on K).  The 24 x 12 generators span Lambda_P,
of rank t + 7d + 8k.  Any vector of norm < 16 in Lambda_P excludes the datum (L has minimum 16)."""
import json, sys, itertools
from pathlib import Path
import numpy as np
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2*10**9)
HERE = Path(__file__).resolve().parent; OP = HERE.parent/'psl2-7-operator'
G = np.array(json.load(open(OP/'gram.json')), dtype=np.int64)
INF = 7
def inv7(a): return pow(a, 5, 7)
def act(m, x):          # m = (a,b,c,d) acting x -> (ax+b)/(cx+d) on P^1(F7)
    a, b, c, d = m
    if x == INF: return INF if c % 7 == 0 else a*inv7(c) % 7
    num, den = (a*x+b) % 7, (c*x+d) % 7
    return INF if den == 0 else num*inv7(den) % 7
def perm(m): return tuple(act(m, x) for x in range(8))
def mul(p, q): return tuple(p[q[x]] for x in range(8))      # p after q
def inv(p):
    r = [0]*8
    for x in range(8): r[p[x]] = x
    return tuple(r)
E_ = tuple(range(8)); Pg = perm((1, 1, 0, 1)); Yg = perm((2, 0, 0, 1)); Wg = perm((0, -1, 1, 0))
assert mul(Wg, mul(Yg, Wg)) == inv(Yg)
# the group
S = {E_}; fr = [E_]
while fr:
    nf = []
    for g in fr:
        for s in (Pg, Yg, Wg):
            h = mul(g, s)
            if h not in S: S.add(h); nf.append(h)
    fr = nf
assert len(S) == 168
Pset = [E_]
for _ in range(6): Pset.append(mul(Pg, Pset[-1]))
cos, seen = [], set()
for g in sorted(S):
    if g in seen: continue
    cos.append(g); seen.update(mul(g, p) for p in Pset)
assert len(cos) == 24
Ypow = [E_, Yg, mul(Yg, Yg)]
cls = {}
for i in range(3):
    for p1 in Pset:
        for p2 in Pset:
            cls[mul(p1, mul(Ypow[i], p2))] = ('B', i)
            cls[mul(p1, mul(Ypow[i], mul(Wg, p2)))] = ('W', i)
assert len(cls) == 168

def gram_lambda(Y, T):
    """Y, T: 12x12 integer matrices in column convention."""
    Yp = [np.eye(12, dtype=np.int64), Y, Y@Y]
    blk = {('B', i): 7*G@Yp[i] for i in range(3)}
    blk.update({('W', i): Yp[(-i) % 3].T@G@T for i in range(3)})
    M = np.zeros((288, 288), dtype=np.int64)
    for a, ga in enumerate(cos):
        gi = inv(ga)
        for b, gb in enumerate(cos):
            M[12*a:12*a+12, 12*b:12*b+12] = blk[cls[mul(gi, gb)]]
    assert (M == M.T).all()
    return M

def analyse(Y, T, deep=False):
    assert (np.linalg.matrix_power(Y, 3) == np.eye(12)).all() and (Y@T@Y == T).all() and (G@T == (G@T).T).all()
    assert (Y.T@G@Y == G).all()
    M = gram_lambda(Y, T)
    ev = np.linalg.eigvalsh(M.astype(float))
    if ev.min() < -1e-6: return dict(psd=False, mineig=float(ev.min()))
    Mp = pari.matrix(288, 288, [int(v) for v in M.flatten()])
    img = pari.qflllgram(Mp, 4)[1]          # basis of the lattice spanned by the generators (as combinations)
    Bm = img.mattranspose()*Mp*img
    rk = int(pari.matsize(Bm)[0])
    R = pari.qflllgram(Bm); Bl = R.mattranspose()*Bm*R
    diag = sorted(int(Bl[i, i]) for i in range(rk))
    out = dict(psd=True, rank=rk, det=str(pari.matdet(Bl)), even=all(int(Bl[i, i]) % 2 == 0 for i in range(rk)),
               lll_diag_min=diag[0], lll_diag=diag[:6])
    if diag[0] >= 16 and deep:
        sv = pari("(G)->qfminim(G,14,1,2)")(Bl)
        out['vectors_below_16'] = int(sv[0])
    return out, Bl
