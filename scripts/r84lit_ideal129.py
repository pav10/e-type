#!/usr/bin/env python3
"""Rank 84: 3-modular ideal lattices (J, Tr(alpha x conj y)) over K = Q(zeta_m), m = 129 = 3*43 or 147 = 3*49, for the
ideals J = PP^a, PP one of the two primes of K above the ramified prime l (43 or 7; l = pi pibar in Z[w], PP | pi,
PP^42 = (pi)), a = 0..21 (a and -a give complex-conjugate, hence isometric, lattices; PP PPbar = (1 - zeta_l')).
These are exactly the ideal classes fixed by Gal(K/Q(w)) that come from ambiguous ideals; a = 0 is the principal class.
alpha = a0 * |1 - zeta_l'|^-a * u (odd a: via a real generator of (1 - zeta_l'), if it can be made totally positive) with a0 a totally positive generator of D^-1 (sqrt -3) and u a totally
positive unit (cyclotomic units and -1, modulo squares).  Then L^* = (sqrt -3)^-1 L: every lattice is even (K/K+
unramified at finite primes), of determinant 3^42 and 3-modular, so min L * min L^* = (min L)^2 / 3.
Each Gram matrix is checked exactly (integral, even, det 3^42, 3 G^-1 integral); LLL + BKZ (fpylll) give vectors whose
norms are recomputed in exact integers: upper bounds for the minimum.
Motivation (results/lit_rank84.md, section 2): the Mordell-Weil lattice of y^2 = x^3 - x + t^43 over F_{3^42}(t) is
expected to be 9 times a lattice of this family for m = 129.
Lattices with a BKZ-<block> bound >= KEEP (env, default 12) are re-run with the blocks in ESC (env, default 50,60).
usage: r84lit_ideal129.py m [bkz_block] [maxunits] [a_list]  -> results/r84lit_ideal129_m<m>.json, best Gram matrix"""
import sys, os, json, math, itertools, time
HERE = os.path.dirname(os.path.abspath(__file__))
os.environ.setdefault('R92_SCRATCH', '/tmp/claude-0/s/163932664219/scratchpad/agentU')
sys.path.insert(0, HERE)
from r92_common import pari, bkz_vectors, getmat
pari.set_real_precision(100)
m = int(sys.argv[1]); block = int(sys.argv[2]) if len(sys.argv) > 2 else 30; maxu = int(sys.argv[3]) if len(sys.argv) > 3 else 8
ESC = [int(x) for x in os.environ.get('ESC', '50,60').split(',') if x]; KEEP = int(os.environ.get('KEEP', '12'))
TAG = os.environ.get('TAG', '')
alist = [int(x) for x in sys.argv[4].split(",")] if len(sys.argv) > 4 else list(range(22))
assert m in (129, 147)
lp, ell = (43, 43) if m == 129 else (49, 7)
n = 84
pari("emb(a, m, k) = subst(lift(a), 'x, exp(2 * Pi * I * k / m))")
pari("gram(al, m) = my(P = polcyclo(m), n = poldegree(P), t = vector(2*n - 1, d, trace(al * Mod('x, P)^(d - n)))); matrix(n, n, i, j, t[i - j + n])")
pari("cvec(a) = my(v = Vecrev(lift(a))); concat(v, vector(%d - #v))~" % n)
pari("hnfq(A) = my(d = denominator(A)); mathnf(d * A) / d")
z = pari("Mod('x, polcyclo(%d))" % m)
ks = [k for k in range(1, m // 2 + 1) if math.gcd(k, m) == 1]; assert len(ks) == 42
emb = lambda a, k: complex(pari("emb")(a, m, k))
isreal = lambda c: all(abs(emb(c, k).imag) <= 1e-12 * abs(emb(c, k)) for k in ks)
w = z ** (m // 3); zl = z ** 3                         # w = zeta_3, zl = zeta_43 (resp. zeta_49)
pi = 7 + w if ell == 43 else 3 + w                     # norms 43, 7
assert int(pari.norm(pi)) == ell ** 42
lam = 1 - zl; beta = 2 - zl - zl ** -1
inv = 1 / pari("Mod(deriv(polcyclo(%d)), polcyclo(%d))" % (m, m)); pg = w - w ** -1
a1 = None
for a in [None] + [a for a in range(1, m) if len(pari.factor(m // math.gcd(a, m))[0]) > 1][:8]:
    wu = pari(1) if a is None else z ** a - z ** (-a)
    for t in range(2 * m):
        c = z ** t * wu * inv * pg
        if isreal(c): a1 = c; break
    if a1 is not None: break
assert a1 is not None
h = int(pari("lift(Mod(2, %d)^-1)" % m))
units = [pari(-1)]
for a in range(2, m // 2 + 1):
    if math.gcd(a, m) != 1: continue
    xi = z ** ((h * (1 - a)) % m) * (1 - z ** a) / (1 - z)
    if isreal(xi): units.append(xi)
sgn = lambda a: [0 if emb(a, k).real > 0 else 1 for k in ks]
S = pari.matrix(len(units), 42, [x for u in units for x in sgn(u)])
St = pari("(M) -> Mod(1,2) * mattranspose(M)")(S)
sol = pari.matinverseimage(St, pari("(v) -> Mod(1,2) * v~")(pari.vector(42, sgn(a1))))
res = dict(m=m, units=len(units), sign_rank=int(pari.matrank(pari("Mod(1,2)") * S)))
ker = pari.matker(St); kdim = len(ker); res["tp_unit_classes_log2"] = kdim
print("m=%d: %d real cyclotomic units, sign rank %d, totally positive classes mod squares 2^%d, tp generator of D^-1 sqrt(-3): %s"
      % (m, len(units), res["sign_rank"], kdim, len(sol) > 0), flush=True)
if len(sol) == 0:
    json.dump(res, open(os.path.join(HERE, "..", "results", "r84lit_ideal129_m%d%s.json" % (m, TAG)), "w")); sys.exit()
a0 = a1
for ci, u in zip([int(pari.lift(x)) for x in sol], units):
    if ci: a0 = a0 * u
assert all(emb(a0, k).real > 0 for k in ks)
# real generator eta of (1 - zeta_l) = PP PPbar (needed for odd a): (zl^(1/2) - zl^(-1/2)) * (imaginary unit); then a
# totally positive generator of D^-1 sqrt(-3) (1 - zeta_l)^-1, if the cyclotomic units provide one
hl = int(pari("lift(Mod(2, %d)^-1)" % lp)); sq = zl ** hl; eta0 = sq - sq ** -1
eta = None
for a in [a for a in range(1, m) if len(pari.factor(m // math.gcd(a, m))[0]) > 1][:8]:
    c = eta0 * (z ** a - z ** (-a))
    if isreal(c): eta = c; break
assert eta is not None and abs(int(pari.norm(eta))) == ell ** 2
b1 = a0 / eta
sol1 = pari.matinverseimage(St, pari("(v) -> Mod(1,2) * v~")(pari.vector(42, sgn(b1))))
odd_ok = len(sol1) > 0
if odd_ok:
    for ci, u in zip([int(pari.lift(x)) for x in sol1], units):
        if ci: b1 = b1 * u
    assert all(emb(b1, k).real > 0 for k in ks)
print("totally positive generator for odd a:", odd_ok, flush=True)
res["odd_a_totally_positive"] = odd_ok
tpu = []
for bits in itertools.product((0, 1), repeat=kdim):
    if len(tpu) >= maxu: break
    v = [0] * len(units)
    for b, j in zip(bits, range(kdim)):
        if b:
            for i in range(len(units)): v[i] ^= int(pari.lift(ker[j][i]))
    u = pari(1)
    for vi, uu in zip(v, units):
        if vi: u = u * uu
    tpu.append(u)
out = []; best = None; t0 = time.time()
for a in alist:
    if a % 2 and not odd_ok: continue
    # Z-basis of J = (pi, lam^a)
    cols = [pari("cvec")(pi * z ** i) for i in range(n)] + [pari("cvec")(lam ** a * z ** i) for i in range(n)]
    B = pari("(v) -> mathnf(matconcat(v))")(cols)
    assert abs(int(pari.matdet(B))) == ell ** a, (a, pari.matdet(B))
    for iu, u in enumerate(tpu):
        al = (a0 if a % 2 == 0 else b1) * beta ** (-(a // 2)) * u
        Gp = pari("(B, A) -> B~ * A * B")(B, pari("gram")(al, m))
        assert pari("(G) -> denominator(G) == 1")(Gp), "not integral"
        assert pari("(G) -> vecsum(vector(#G, i, G[i,i] % 2)) == 0")(Gp), "odd"
        assert pari.matdet(Gp) == 3 ** 42
        assert pari("(G) -> denominator(3 * G^-1) == 1")(Gp)
        G = [[int(Gp[i][j]) for j in range(n)] for i in range(n)]
        sv = bkz_vectors(G, block); used = [block]
        for b2 in ESC:                       # escalate on the lattices that BKZ-<block> does not kill
            if sv[0][0] < KEEP: break
            s2 = bkz_vectors(G, b2); used.append(b2)
            if s2[0][0] < sv[0][0]: sv = s2
        m1 = sv[0][0]
        Gx = pari.matrix(n, n, [c for row in G for c in row]); ux = pari.vector(n, sv[0][1])
        assert int(pari("(u, G) -> u * G * u~")(ux, Gx)) == m1          # exact norm of the stored vector
        rec = dict(a=a, unit=iu, blocks=used, min_le=m1, product_le=m1 * m1 / 3, norms=[v[0] for v in sv[:6]], vec=sv[0][1])
        out.append(rec)
        print("m=%d a=%d unit %d blocks %s: min <= %d  (min*min^* <= %.2f)  next %s  [%.0fs]" % (m, a, iu, used, m1, m1 * m1 / 3, rec["norms"][1:5], time.time() - t0), flush=True)
        if best is None or m1 > best[0]: best = (m1, G, rec)
        res["lattices"] = out
        json.dump(res, open(os.path.join(HERE, "..", "results", "r84lit_ideal129_m%d%s.json" % (m, TAG)), "w"))
res["best"] = {k: best[2][k] for k in ("a", "unit", "min_le", "product_le")}
json.dump({"m": m, "G": best[1], **res["best"], "vec": best[2]["vec"], "bkz_block": block},
          open(os.path.join(HERE, "..", "results", "r84lit_ideal129_m%d%s_best_gram.json" % (m, TAG)), "w"))
json.dump(res, open(os.path.join(HERE, "..", "results", "r84lit_ideal129_m%d%s.json" % (m, TAG)), "w"))
print("best:", res["best"])
