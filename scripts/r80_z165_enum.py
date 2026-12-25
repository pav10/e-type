#!/usr/bin/env python3
"""Enumerate the rank-1 (ideal-lattice) genus of the 5-modular target (5; 40; 20, 20) over K = Q(zeta_m), m = 165
(PLAN 8.36; results/aut_types80.md, pattern a = (sqrt 5)).  Generic in m with 5 | m and m not a prime power
(K/K+ unramified at every finite prime), so it can be tested on m = 15 (degree 8) and m = 55 (degree 40).

Lattices: M = (J, Tr(a0 x conj(y))) even unimodular, i.e. J conj(J) a0 = D_K^{-1}, a0 >> 0 in K+;
L = (J, Tr(beta a0 x conj(y))) with beta = 2 - zeta_5 - zeta_5^{-1} (totally positive, (beta) = (sqrt 5)-part), which is
5-modular of determinant 5^(n/2) [asserted below].  All Hermitian classes: J over Cl(K) (up to Galois, which permutes
the classes and preserves minima), a0 over totally positive units of K+ modulo norms N(U_K).
Each L is tested: det, even, then LLL/BKZ for a vector of norm < TARGET (default 20; for m = 165 the target).
Class group from bnfinit (GRH-conditional, PARI default).
usage: r80_z165_enum.py m [bnf_file] [target] [bkz_block]"""
import sys, os, json, time
import cypari2
pari = cypari2.Pari(); pari.allocatemem(4 * 10**9)

def P(block):
    """run a block of GP statements, one per line (no multi-line statements, no GP comments)"""
    for line in block.strip().splitlines():
        if line.strip(): pari(line.strip())
m = int(sys.argv[1]); bnffile = sys.argv[2] if len(sys.argv) > 2 and sys.argv[2] != "-" else None
TARGET = int(sys.argv[3]) if len(sys.argv) > 3 else 20
BLOCK = int(sys.argv[4]) if len(sys.argv) > 4 else 20
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "r80_z%d_enum.json" % m)
t0 = time.time()
pari("m = %d; f = polcyclo(m); n = poldegree(f)" % m)
if bnffile:
    pari("K = read(\"%s\")" % bnffile)
else:
    pari("K = bnfinit(f, 1)")
pari("if(K.pol != f, error(\"bnf polynomial is not polcyclo(m)\"))")
n = int(pari("n"))
print("m = %d, degree %d, class group %s, %.1f s" % (m, n, pari("K.cyc"), time.time() - t0), flush=True)

# --- Galois action: sigma_a (zeta -> zeta^a) on ideals; complex conjugation = sigma_{-1}
P("""
cj(z) = subst(lift(z), x, Mod(x, f)^(m-1));
sg(z, a) = subst(lift(z), x, Mod(x, f)^a);
GA = [a | a <- [1..m-1], gcd(a, m) == 1];
idsig(Id, a) = my(H = idealhnf(K, Id), B = vector(n, j, sg(Mod(nfbasistoalg(K, H[,j]), f), a))); idealhnf(K, matconcat(vector(n, j, nfalgtobasis(K, B[j]))));
dlog(Id) = bnfisprincipal(K, Id, 0);
cyc = K.cyc; gens = K.gen; r = #cyc;
""")
r = int(pari("r"))
cyc = [int(c) for c in pari("cyc")]
h = 1
for c in cyc: h *= c
print("h(K) = %d" % h, flush=True)
# matrices of sigma_a on Cl(K) (exponent vectors)
pari("SIG = vector(#GA, i, matconcat(vector(r, j, dlog(idsig(gens[j], GA[i])))))")
print("Galois action on Cl(K) computed, %.1f s" % (time.time() - t0), flush=True)

def vec_key(v):
    return tuple(int(v[i]) % cyc[i] for i in range(r))

# orbits of Cl(K) under Gal (enumerate exponent vectors)
import itertools
seen = set(); reps = []
SIG = [[[int(pari("SIG[%d][%d,%d]" % (i + 1, a + 1, b + 1))) for b in range(r)] for a in range(r)] for i in range(int(pari("#GA")))]
for e in itertools.product(*[range(c) for c in cyc]):
    if e in seen: continue
    if os.environ.get("NO_GALOIS"):
        seen.add(e); reps.append(e); continue
    orb = set()
    for S in SIG:
        img = tuple(sum(S[a][b] * e[b] for b in range(r)) % cyc[a] for a in range(r))
        orb.add(img)
    seen |= orb; reps.append(e)
print("%d Galois orbits on Cl(K)" % len(reps), flush=True)

# --- units, signs at the real places of K+ (one complex embedding per conjugate pair)
P("""
zz = Mod(x, f);
U = concat([Mod(lift(K.tu[2]), f)], vector(#K.fu, i, Mod(lift(K.fu[i]), f)));
emb(z) = vector(n/2, k, subst(lift(z), x, exp(2*Pi*I*[c | c <- [1..m-1], gcd(c, m) == 1 && c < m/2][k]/m)));
sgn(z) = apply(t -> if(real(t) > 0, 0, 1), emb(z));
""")
# real form of a unit: find j with zeta^j u real
P("""
realunit(u) = for(j = 0, 2*m-1, my(w = zz^j * u); if(cj(w) == w, return(w))); 0;
""")
pari("RU = [realunit(U[i]) | i <- [2..#U]]")
# U_K = mu * U+ (Q = 1) or [U_K : mu U+] = 2 (Q = 2, always for m not a prime power).
pari("bad = [i | i <- [1..#RU], RU[i] == 0]; good = [RU[i] | i <- [1..#RU], RU[i] != 0]")
Q = 1 if int(pari("#bad")) == 0 else 2
print("unit index Q = %d" % Q, flush=True)
if Q == 2:
    # u -> class of u / conj(u) in mu / mu^2 has kernel mu U+; b1 * b_j and b1^2 are real up to roots of unity
    pari("b1 = U[bad[1] + 1]; RU = concat(good, concat([realunit(b1^2)], [realunit(b1 * U[bad[k] + 1]) | k <- [2..#bad]]))")
    assert int(pari("#select(t -> t == 0, RU)")) == 0
    pari("NB = realunit(b1 * cj(b1))")   # extra norm, not a square in U+ in general
pari("RU = concat([Mod(-1, f)], RU); SM = matconcat(vector(#RU, i, sgn(RU[i])~))")
# exponent vectors of the RU in the basis of K.fu (bnfisunit), to reduce N(U_K) mod squares of U+
pari("EX = matconcat(vector(#RU, i, Col(bnfisunit(K, lift(RU[i]))[1..#K.fu])))")
nru = int(pari("#RU"))
# F2-space V = U+ / (U+)^2 with basis RU (RU generates U+ modulo torsion {+-1}: check index via EX)
pari("idx = abs(matdet(EX[, 2..#RU]))")
print("index of <real-unit basis> in U_K / mu (expected %d): %s" % (Q, pari("idx")), flush=True)
pari("KER = Mod(matker(Mod(SM, 2)), 2)")              # totally positive classes in V
if Q == 2:
    pari("w = matsolve(EX[, 2..#RU], Col(bnfisunit(K, lift(NB))[1..#K.fu])); w = concat([0], w~)")   # sign coordinate irrelevant: NB >> 0
    pari("if(denominator(w) != 1, error(\"norm unit not in U+\")); if(vecmax(sgn(NB)) != 0, error(\"NB not totally positive\"))")
    pari("Wn = Mod(w~, 2)")
    # coset representatives of span(KER) / <Wn> (Wn lies in span(KER) because NB >> 0)
    pari("KER = matimage(KER); c = matinverseimage(KER, Wn)")
    pari("Bq = if(c == 0, KER, my(S = matsupplement(c)); KER * S[, 2..#S])")
else:
    pari("Bq = matimage(KER)")
pari("dq = #Bq")
dq = int(pari("dq"))
pari("TP = vector(2^dq, s, my(e = vector(dq, i, bittest(s-1, i-1))~, v = lift(Bq * e)); prod(i = 1, #RU, RU[i]^(v[i] % 2)))")
k_tp = int(pari("#TP"))
print("a0 choices per ideal class (totally positive units mod norms): %d" % k_tp, flush=True)

# --- lattice of (J, Tr(c x conj y)) via traces t_k = Tr(c zeta^k)
P("""
beta = 2 - zz^(m/5) - zz^(4*m/5);
gram(J, c) = my(H = idealhnf(K, J), B = matconcat(vector(n, j, Colrev(lift(nfbasistoalg(K, H[, j])), n))), t = vector(m, k, trace(c * zz^(k-1))), T = matrix(n, n, i, j, t[((i-1)-(j-1)) % m + 1])); B~ * T * B;
""")

def a0_for(J):
    """real totally positive a0 with J conj(J) a0 = D, or None."""
    pari("JJ = idealmul(K, idealmul(K, %s, idsig(%s, m-1)), K.diff)" % (J, J))
    pari("pr = bnfisprincipal(K, JJ, 1)")
    if any(int(e) != 0 for e in pari("pr[1]")):
        return None
    pari("g = Mod(nfbasistoalg(K, pr[2]), f); g = lift(g); g = Mod(g, f)")
    # make g real: g * u with u root of unity
    ok = pari("my(w = 0, cand = if(%d == 2, [1, b1], [1])); for(k = 1, #cand, for(j = 0, 2*m-1, my(t = zz^j * cand[k] * g); if(cj(t) == t, w = t; break(2)))); w" % Q)
    if ok == 0:
        return None
    pari("g = %s; s = sgn(g); sol = matsolvemod(SM, 2, s~)" % ok)
    if pari("sol") == 0:
        return None
    pari("v = prod(i = 1, #RU, RU[i]^(lift(sol[i]) % 2)); a0 = 1 / (g * v)")
    assert pari("vecmax(sgn(a0)) == 0"), "a0 not totally positive"
    return "a0"

results = {"m": m, "h": h, "orbits": len(reps), "target": TARGET, "tested": 0, "killed": 0, "survivors": [],
           "no_form": 0, "notes": "GRH-conditional class group; Galois orbits on Cl(K); a0 over TP units mod squares"}
for idx, e in enumerate(reps):
    pari("J = idealfactorback(K, gens, [%s]~)" % ",".join(str(x) for x in e) if r > 0 else "J = 1")
    if a0_for("J") is None:
        results["no_form"] += 1; continue
    for j in range(k_tp):
        pari("c = beta * a0 * TP[%d]; G = gram(J, c)" % (j + 1))
        if idx == 0 and j == 0:
            pari("G1 = gram(J, a0 * TP[%d])" % (j + 1))
            print("check: det M = %s, det L = %s (expect 1 and 5^%d)" % (pari("matdet(G1)"), pari("factor(matdet(G))"), n // 2), flush=True)
        d = pari("matdet(G)"); ev = pari("vecmin(vector(n, i, G[i,i] % 2)) == 0 && vecmax(vector(n, i, G[i,i] % 2)) == 0")
        assert d == pari("5^(n/2)") and ev, "det/evenness check failed"
        mn = int(pari("my(R = qflllgram(G)); vecmin(vector(n, i, (R~ * G * R)[i, i]))"))
        results["tested"] += 1
        if mn < TARGET:
            results["killed"] += 1
        else:
            results["survivors"].append({"class": list(e), "unit": j, "lll_min": mn})
            print("survivor after LLL: class %s unit %d min %d" % (e, j, mn), flush=True)
    if idx % 20 == 0:
        print("%d/%d orbits, tested %d, killed %d, %.0f s" % (idx + 1, len(reps), results["tested"], results["killed"], time.time() - t0), flush=True)
        json.dump(results, open(OUT, "w"), indent=1)
json.dump(results, open(OUT, "w"), indent=1)
print("done:", {k: results[k] for k in ("h", "orbits", "tested", "killed", "no_form")}, "survivors", len(results["survivors"]), flush=True)
