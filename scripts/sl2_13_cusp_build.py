#!/usr/bin/env python3
"""Rank-72 lattices of SL2(13) from a cuspidal character of degree 12 (theta of order 14 on the norm-one group of F_169).
Model: functions f on F_169 with f(u x) = theta(u)^-1 f(x) for N(u) = 1;  T f = psi(N x) f,
S f(y) = -(1/13) sum_x psi(Tr(x conj y)) f(x).  Entries in Q(zeta_91).  As a QG-module V = W^12 with W irreducible of
dimension 72, End_G(W) = quaternion algebra over F = Q(zeta_7)^+.  W = QG.v with v fixed by an element of order 7.
Output results/sl2_13c_lattice.json: Gram matrices B0, B1, B2 of Tr(rho^k <x, y>), rho = zeta_7 + 1/zeta_7, on a Z-basis
of M = O_F.ZG.v, and the generators.   Gram(a0 + a1 rho + a2 rho^2) = a0 B0 + a1 B1 + a2 B2."""
import sys, json, os, random, time
import cypari2
pari = cypari2.Pari(); pari.allocatemem(6 * 10**9)
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
q = 13; t0 = time.time()
# F_169 = F_13[i], i^2 = 2
def mul(a, b): return ((a[0] * b[0] + 2 * a[1] * b[1]) % q, (a[0] * b[1] + a[1] * b[0]) % q)
def conj(a): return (a[0], (-a[1]) % q)
def nrm(a): return (a[0] * a[0] - 2 * a[1] * a[1]) % q
def tr(a): return (2 * a[0]) % q
els = [(a, b) for a in range(q) for b in range(q) if (a, b) != (0, 0)]
mu = [u for u in els if nrm(u) == 1]; assert len(mu) == 14
def order(u):
    k, w = 1, u
    while w != (1, 0): w = mul(w, u); k += 1
    return k
gen = next(u for u in mu if order(u) == 14)
pw = {}; w = (1, 0)
for k in range(14): pw[w] = k; w = mul(w, gen)
reps = []; seen = set()
for x in els:
    if x in seen: continue
    reps.append(x); seen |= {mul(u, x) for u in mu}
assert len(reps) == 12
# zeta_91: z13 = z^7, z14 = -z7^4-type; use z7 = z^13, z14 = -z7^4 (order 14)
pari("Phi = polcyclo(91); z = Mod(x, Phi); z13 = z^7; z7 = z^13; z14 = -z7^4; hh = 12; dK = 72")
assert pari("z14^7 == -1 && z14^2 != 1")
S = [[None] * 12 for _ in range(12)]
for i, xi in enumerate(reps):
    for j, xj in enumerate(reps):
        terms = {}
        for u in mu:
            e13 = tr(mul(mul(u, xi), conj(xj))); e14 = (-pw[u]) % 14
            terms[(e13, e14)] = terms.get((e13, e14), 0) + 1
        S[j][i] = "(" + "+".join("%d*z13^%d*z14^%d" % (c, a, b) for (a, b), c in terms.items()) + ")"
pari("S = -[" + ";".join(",".join(r) for r in S) + "]/13")
pari("T = matdiagonal([" + ",".join("z13^%d" % nrm(x) for x in reps) + "])")
assert pari("S^4 == matid(hh)") and pari("T^13 == matid(hh)")
if pari("S^2 != -matid(hh)"): print("S^2 is not -1:", pari("S^2 == matid(hh)"))
if pari("(S*T)^3 == -S^2"): pari("S = -S")
assert pari("(S*T)^3 == S^2"), "braid relation fails"
print("representation built: S^2 = -1: %s  (%.0f s)" % (bool(pari("S^2 == -matid(hh)")), time.time() - t0), flush=True)
# element of order 7 and a fixed vector
rng = random.Random(3); g7 = None
for k in range(1, 13):
    for l in range(1, 13):
        pari("g = S * T^%d * S * T^%d" % (k, l))
        if pari("g^7 == matid(hh)") and not pari("g == matid(hh)"): g7 = (k, l); break
        if pari("g^7 == -matid(hh)"): pari("g = g^2"); g7 = (k, l); break
    if g7: break
assert g7, "no element of order 7 found"
pari("v = sum(k = 0, 6, g^k) * vectorv(hh, i, i == 1)")
if pari("v == 0"): pari("v = sum(k = 0, 6, g^k) * vectorv(hh, i, i == 2)")
assert not pari("v == 0")
pari("toQ(w) = my(c = List()); for(i = 1, hh, my(p = lift(w[i])); for(j = 0, dK - 1, listput(c, polcoeff(p, j)))); Col(c)")
pari("fromQ(c) = vector(hh, i, Mod(sum(j = 0, dK - 1, c[(i-1)*dK + j + 1] * x^j), Phi))~")
n = 72
pari("W = Mat(toQ(v)); cur = v"); rank = 1; k = 0
while rank < n:
    k += 1
    pari("cur = S * (T^%d * cur)" % rng.randrange(1, q))
    pari("W2 = matconcat([W, toQ(cur)])"); r2 = int(pari("matrank(W2)"))
    if r2 > rank: rank = r2; pari("W = W2")
    assert k < 40 * n
pari("rho = z7 + 1/z7")
pari("W3 = matconcat([W, toQ(S * (T^5 * cur)), toQ(T * cur), toQ(rho * cur)])"); r3 = int(pari("matrank(W3)"))
print("Q-span of the orbit: dimension %d after %d steps; stable: %s (%.0f s)" % (rank, k, r3 == n, time.time() - t0), flush=True)
assert r3 == n
pari("act(A) = matinverseimage(W, matconcat(vector(#W, j, toQ(A * fromQ(W[,j])))))")
pari("SW = act(S); TW = act(T); RW = act(rho * matid(hh))")
assert pari("(SW*TW)^3 == SW^2") and pari("RW^3 + RW^2 - 2*RW - 1 == 0")
# trace form of Q(zeta_91) on the power basis: Tr(zeta^k) = Ramanujan sum
pari("rs(k) = sumdiv(gcd(k, 91), d, d * moebius(91 / d))")
pari("blk = matrix(dK, dK, i, j, rs(i - j))")
pari("GV = matrix(hh*dK, hh*dK, i, j, if((i-1)\\dK == (j-1)\\dK, blk[(i-1)%dK + 1, (j-1)%dK + 1], 0))")
pari("GW = W~ * GV * W")
assert pari("SW~ * GW * SW == GW") and pari("TW~ * GW * TW == GW") and pari("RW~ * GW == GW * RW")
pari("B = matid(n)[,1..1]".replace("n", str(n)))
pari("hnfq(A) = my(d = denominator(A)); mathnf(d * A) / d")
it = 0
while True:
    it += 1
    pari("B2 = hnfq(matconcat([B, SW*B, TW*B, RW*B]))")
    if pari("B2 == B"): break
    pari("B = B2"); assert it < 300
assert int(pari("#B")) == n
print("invariant lattice found after %d rounds (%.0f s)" % (it, time.time() - t0), flush=True)
pari("G0 = B~ * GW * B; G1 = B~ * GW * RW * B; G2 = B~ * GW * RW^2 * B")
pari("c = content(matconcat([G0, G1, G2])); G0 /= c; G1 /= c; G2 /= c")
pari("U = qflllgram(G0, 1); G0 = U~*G0*U; G1 = U~*G1*U; G2 = U~*G2*U; B = B * U")
pari("SM = B^-1 * SW * B; TM = B^-1 * TW * B; RM = B^-1 * RW * B")
assert pari("denominator(SM) == 1 && denominator(TM) == 1 && denominator(RM) == 1 && G1 == G1~ && G2 == G2~")
print("B0: det =", pari("factor(matdet(G0))"), " min diag", pari("vecmin(vector(#G0, i, G0[i,i]))"))
def tolist(name): return [[int(c) for c in row] for row in pari("Vec(%s~)" % name)]
json.dump({"rank": n, "B0": tolist("G0"), "B1": tolist("G1"), "B2": tolist("G2"), "S": tolist("SM"), "T": tolist("TM"), "rho": tolist("RM")},
          open(R + "/results/sl2_13c_lattice.json", "w"))
print("written results/sl2_13c_lattice.json (%.0f s)" % (time.time() - t0))
