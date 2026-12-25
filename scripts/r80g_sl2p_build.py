#!/usr/bin/env python3
# (r80g: copy of scripts/sl2p_build.py writing results/r80g_sl2_<p>_*.json instead of results/sl2_<p>_*.json)
"""Rank-2(p-1) lattices of SL2(p), p = 1 mod 4 ("cyclo-quaternionic", Nebe 1998), built from the Weil representation.
V = odd functions on F_p (dimension (p-1)/2 over K = Q(zeta_p)); T = diag(zeta^(x^2)), S = Fourier transform / Gauss sum.
As a QG-module V is a multiple of one irreducible W of dimension 2(p-1) with End = totally definite quaternion algebra
over F = Q(sqrt p).  W = QG.v for v fixed by the 4th-power torus.  M = O_F . ZG . v.  Invariant forms on W:
b_a(x, y) = Tr_{K/Q}(a <x, y>), a in F totally positive.  Output: Gram matrices B1 (a = 1) and B2 (a = omega = (1+sqrt p)/2),
both on one Z-basis of M, so Gram(x + y omega) = x B1 + y B2.   usage: sl2p_build.py p"""
import sys, json, os, random, time
import cypari2
pari = cypari2.Pari(); pari.allocatemem(4 * 10**9)
p = int(sys.argv[1]) if len(sys.argv) > 1 else 37
assert p % 4 == 1 and pari.isprime(p)
h = (p - 1) // 2; n = 2 * (p - 1); dK = p - 1
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
t0 = time.time()
pari("pp = %d; Phi = polcyclo(pp); z = Mod(x, Phi); hh = %d" % (p, h))
pari("T = matdiagonal(vector(hh, i, z^(i^2)))")
pari("Gs = sum(t = 0, pp - 1, z^(t^2))")
pari("S = matrix(hh, hh, yy, xx, z^(2*xx*yy) - z^(-2*xx*yy)) / Gs")
assert pari("Gs^2 == pp") and pari("S^2 == -matid(hh)")
if pari("(S*T)^3 == matid(hh)"): pari("S = -S")
assert pari("(S*T)^3 == S^2") and pari("T^pp == matid(hh)")
# these relations do not present SL2(p); that <S, T> is SL2(p) is checked in scripts/audit_sl2p_group.py (order, perfect, centre)
g = int(pari.znprimroot(p).lift()); e4 = 4 if p % 8 == 5 else 8   # r80g: for p = 1 mod 8, -1 is a 4th power and the 4th-power vector vanishes; use 8th powers
C0 = sorted({pow(g, e4 * k, p) for k in range(h)})
v = [0] * h
for xx in C0:
    if xx <= h: v[xx - 1] += 1
    else: v[p - xx - 1] -= 1
pari("v = %s~" % str(v))
if p % 8 == 1:
    # r80g: for p = 1 mod 8 the torus vector generates W^k with k > 1.  Use instead w = sum_j g^j e_1 with g = S T^e of
    # order 7 (7 | p + 1): W occurs once in Q[G/<g>] (<eta, 1_<g>^G> = 2 = Schur index), so QG.w = W for every w != 0
    # fixed by g.  (Valid for p = 41; asserted below by the rank.)
    for e in range(1, p):
        pari("Mg = S * T^%d" % e)
        if pari("Mg^7 == matid(hh) && Mg != matid(hh)"): break
    else: raise SystemExit("no element S T^e of order 7")
    pari("v = sum(j = 0, 6, Mg^j * vectorv(hh, i, i == 1))")
    assert not pari("v == 0"), "averaged vector vanishes"
    print("p = 1 mod 8: v = average of e_1 over <S T^%d> (order 7)" % e, flush=True)
pari("toQ(w) = concat(vector(hh, i, Vec(lift(w[i]) + O(x^%d))~ ))" % dK)       # K^h -> Q^(h (p-1)), low degree first
pari("toQ(w) = my(c = List()); for(i = 1, hh, my(q = lift(w[i])); for(j = 0, %d, listput(c, polcoeff(q, j)))); Col(c)" % (dK - 1))
# ---- Q-span of the orbit
rng = random.Random(1)
pari("orb = List([v]); ")
vecs = ["v"]
pari("cur = v")
cols = [pari("toQ(v)")]
words = [""]
frontier = [("v", "")]
pari("W = Mat(toQ(v))")
rank = 1; k = 0
while rank < n:
    k += 1
    e = rng.randrange(1, p)
    pari("cur = S * (T^%d * cur)" % e)
    pari("W2 = matconcat([W, toQ(cur)])")
    r2 = int(pari("matrank(W2)"))
    if r2 > rank:
        rank = r2; pari("W = W2")
    assert k < 20 * n, "orbit does not span dimension %d" % n
print("p = %d: Q-span of the orbit has dimension %d after %d steps (%.0f s)" % (p, rank, k, time.time() - t0), flush=True)
pari("W3 = matconcat([W, toQ(S * (T^3 * cur)), toQ(Gs * cur)])"); assert int(pari("matrank(W3)")) == n
# ---- generators and sqrt(p) in W-coordinates
pari("fromQ(c) = vector(hh, i, Mod(Pol(vecextract(c, concat(\"\", Str((i-1)*%d+1, \"..\", i*%d)))), Phi))" % (dK, dK))
pari("fromQ(c) = vector(hh, i, Mod(sum(j = 0, %d, c[(i-1)*%d + j + 1] * x^j), Phi))~" % (dK - 1, dK))
pari("act(A) = matinverseimage(W, matconcat(vector(#W, j, toQ(A * fromQ(W[,j])))))")
pari("SW = act(S); TW = act(T); RW = act(Gs * matid(hh))")
assert pari("SW^2 == -matid(#W)") and pari("(SW*TW)^3 == SW^2") and pari("RW^2 == pp * matid(#W)")
print("generators on W computed (%.0f s)" % (time.time() - t0), flush=True)
# ---- form b_1 on V_Q: block (p I - J) for the power basis 1..zeta^(p-2)
pari("blk = matrix(%d, %d, i, j, if(i == j, pp - 1, -1))" % (dK, dK))
pari("GV = matrix(hh*%d, hh*%d, i, j, if((i-1)\\%d == (j-1)\\%d, blk[(i-1)%%%d + 1, (j-1)%%%d + 1], 0))" % (dK, dK, dK, dK, dK, dK))
pari("GW = W~ * GV * W")
assert pari("SW~ * GW * SW == GW") and pari("TW~ * GW * TW == GW") and pari("RW~ * GW == GW * RW")
# ---- spin: M = Z[S, T, omega] . v   (v is the first basis vector of W)
pari("om = (matid(#W) + RW) / 2")
pari("B = matid(#W)[,1..1]")
pari("hnfq(A) = my(d = denominator(A)); mathnf(d * A) / d")
it = 0
while True:
    it += 1
    pari("B2 = hnfq(matconcat([B, SW*B, TW*B, om*B]))")
    if pari("B2 == B"): break
    pari("B = B2")
    assert it < 200
assert int(pari("#B")) == n
print("invariant lattice M found after %d rounds (%.0f s)" % (it, time.time() - t0), flush=True)
pari("G1 = B~ * GW * B; G2 = B~ * GW * om * B")
pari("c = content(matconcat([G1, G2])); G1 = G1 / c; G2 = G2 / c")
pari("U = qflllgram(G1, 1); G1 = U~ * G1 * U; G2 = U~ * G2 * U; B = B * U")
pari("SM = B^-1 * SW * B; TM = B^-1 * TW * B; OM = B^-1 * om * B")
assert pari("denominator(SM) == 1 && denominator(TM) == 1 && denominator(OM) == 1 && G2 == G1 * OM && G2 == G2~")
d1 = pari("matdet(G1)"); 
print("B1: det =", pari("factor(matdet(G1))"), " even:", bool(pari("vecmax(vector(#G1, i, G1[i,i] % 2)) == 0")), " min diag", pari("vecmin(vector(#G1, i, G1[i,i]))"))
def tolist(name): return [[int(c) for c in row] for row in pari("Vec(%s~)" % name)]
out = {"p": p, "rank": n, "content_removed": str(pari("c")), "B1": tolist("G1"), "B2": tolist("G2"), "S": tolist("SM"), "T": tolist("TM"), "omega": tolist("OM")}
json.dump(out, open(R + "/results/r80g_sl2_%d_lattice.json" % p, "w"))
print("written results/sl2_%d_lattice.json (%.0f s)" % (p, time.time() - t0))
