#!/usr/bin/env python3
"""SL2(81) on its 40-dimensional odd Weil representation (character eta of degree (q-1)/2, rational, Schur index 2),
realised over Q(w), w = exp(2 pi i/3); restriction of scalars gives the irreducible rational 80-dim representation.
  F81 = F3[t]/(f), psi(x) = w^Tr(x), basis e_x = delta_x - delta_{-x} (x in a set of representatives of F81*/{+-1}).
  u(b): f(x) -> psi(b x^2) f(x);  d(a): f(x) -> chi(a) f(a x) (variant chosen by the homomorphism test);
  W: f(x) -> c * sum_y psi(s*2xy) f(y),  c = +-1/9 (variant chosen by the test).
Checks: rho(g) rho(h) = rho(gh) on random pairs (numerical, double precision), character values on classes.
Then: real 80x80 matrices (basis (e_x, w e_x)), the Z-closure L of Z^80 under the generators (exact, PARI), the form
Tr_{Q(w)/Q} of the standard Hermitian form, written as Gram matrix of L, and the generators on L (column convention).
Output: <SCR>/w81/sl81.json  {gens: [u1, d, W] integer matrices (columns, L-coordinates), G: Gram (primitive integral)}."""
import sys, os, json, random, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ.setdefault("R92_SCRATCH", "/tmp/claude-0/s/163932664219/scratchpad/agentN")
from r92_common import pari, setmat, getmat, SCR
q = 81
# ---- F81 = F3[t]/(f), elements as integers (base-3 digits = coefficients of 1, t, t^2, t^3)
def poly_mul_mod(a, b, f):
    pa = [(a // 3 ** i) % 3 for i in range(4)]; pb = [(b // 3 ** i) % 3 for i in range(4)]
    pr = [0] * 7
    for i in range(4):
        for j in range(4): pr[i + j] = (pr[i + j] + pa[i] * pb[j]) % 3
    for k in range(6, 3, -1):           # reduce t^k with t^4 = -(f0 + f1 t + f2 t^2 + f3 t^3)
        c = pr[k]
        if c:
            pr[k] = 0
            for i in range(4): pr[k - 4 + i] = (pr[k - 4 + i] - c * f[i]) % 3
    return sum(pr[i] * 3 ** i for i in range(4))
def add(a, b): return sum((((a // 3 ** i) + (b // 3 ** i)) % 3) * 3 ** i for i in range(4))
def neg(a): return sum(((-(a // 3 ** i)) % 3) * 3 ** i for i in range(4))
for f in itertools.product(range(3), repeat=4):
    if f[0] == 0: continue
    MUL = [[poly_mul_mod(a, b, f) for b in range(q)] for a in range(q)]
    # primitive element: order 80
    def order(a):
        x, k = a, 1
        while x != 1: x = MUL[x][a]; k += 1
        return k
    if all(any(MUL[a][b] == 1 for b in range(1, q)) for a in range(1, q)):
        if order(3) == 80: break                        # t (= integer 3) is primitive
F = f
zeta = 3
inv = [0] * q
for a in range(1, q):
    inv[a] = next(b for b in range(1, q) if MUL[a][b] == 1)
def mul(a, b): return MUL[a][b]
def power(a, e):
    r = 1
    for _ in range(e): r = MUL[r][a]
    return r
def tr(x):
    s, y = 0, x
    for _ in range(4): s = add(s, y); y = power(y, 3)
    assert s < 3
    return s
SQ = set(mul(x, x) for x in range(1, q))
chi = [0] + [1 if a in SQ else -1 for a in range(1, q)]
reps = []; seen = set()
for x in range(1, q):
    if x not in seen: reps.append(x); seen.add(x); seen.add(neg(x))
n = len(reps); assert n == 40
pos = {}
for i, x in enumerate(reps): pos[x] = (i, 1); pos[neg(x)] = (i, -1)
w = np.exp(2j * np.pi / 3)
two = 2
# operators as dicts on the odd basis: exact form (Q(w) entries as (a, b) = a + b w), and numeric
def U(b):
    M = np.zeros((n, n), complex)
    for i, x in enumerate(reps): M[i, i] = w ** tr(mul(b, mul(x, x)))
    return M
def Dm(a, var):
    M = np.zeros((n, n), complex)
    for j, y in enumerate(reps):        # (D f)(x) = chi(a) f(a x)  =>  D e_y = chi(a) e_{a^-1 y}  (var 0) or a <-> a^-1 (var 1)
        aa = inv[a] if var == 0 else a
        i, s = pos[mul(aa, y)]; M[i, j] = chi[a] * s
    return M
def Wm(sgn, c):
    M = np.zeros((n, n), complex)
    for i, x in enumerate(reps):
        for j, y in enumerate(reps):
            # (W e_y)(x) = c (psi(s 2 x y) - psi(-s 2 x y))
            t = tr(mul(two, mul(x, y))) if sgn == 1 else tr(neg(mul(two, mul(x, y))))
            M[i, j] = c * (w ** t - w ** ((-t) % 3))
    return M
def sl_mul(g, h):
    (a, b), (c, d) = g; (e, f_), (g2, h2) = h
    return ((add(mul(a, e), mul(b, g2)), add(mul(a, f_), mul(b, h2))), (add(mul(c, e), mul(d, g2)), add(mul(c, f_), mul(d, h2))))
def rho(g, var, sgn, c):
    (A, B), (C, D) = g
    if C == 0: return Dm(A, var) @ U(mul(B, inv[A]))
    al = neg(C); be = mul(A, inv[C]); ga = mul(D, inv[C])
    return U(be) @ Wm(sgn, c) @ Dm(al, var) @ U(ga)
def rand_sl(rng):
    while True:
        a, b, c = rng.randrange(q), rng.randrange(q), rng.randrange(q)
        if a == 0: continue
        d = mul(add(1, mul(b, c)), inv[a])
        return ((a, b), (c, d))
rng = random.Random(5); found = None
for var, sgn, c in itertools.product((0, 1), (1, -1), (1 / 9, -1 / 9)):
    ok = True
    for _ in range(6):
        g, h = rand_sl(rng), rand_sl(rng)
        if np.abs(rho(g, var, sgn, c) @ rho(h, var, sgn, c) - rho(sl_mul(g, h), var, sgn, c)).max() > 1e-8: ok = False; break
    if ok: found = (var, sgn, c); break
assert found, "no variant is a homomorphism"
var, sgn, c = found
for _ in range(200):
    g, h = rand_sl(rng), rand_sl(rng)
    assert np.abs(rho(g, var, sgn, c) @ rho(h, var, sgn, c) - rho(sl_mul(g, h), var, sgn, c)).max() < 1e-8
# character values: trace on u(1), u(zeta), -1, order-41 element
mone = ((neg(1), 0), (0, neg(1)))
print("variant", found, " tr u(1) =", np.round(np.trace(U(1)), 6), " tr u(zeta) =", np.round(np.trace(U(zeta)), 6),
      " tr(-1) =", np.round(np.trace(rho(mone, var, sgn, c)), 6))
# exact matrices over Q(w): every entry of U, D, W is in Z[w] / 9
def to_qw(z, den):
    # z = a + b w numerically, a, b in Z/den
    b = z.imag / (np.sqrt(3) / 2); a = z.real + b / 2
    A, Bq = round(a * den), round(b * den)
    assert abs(A - a * den) < 1e-6 and abs(Bq - b * den) < 1e-6
    return A, Bq
def realify(M, den):
    R = [[0] * (2 * n) for _ in range(2 * n)]
    for i in range(n):
        for j in range(n):
            a, b = to_qw(M[i, j], den)
            # multiplication by a + b w on (1, w): columns (a, b) and (-b, a - b)
            R[2 * i][2 * j] += a; R[2 * i + 1][2 * j] += b
            R[2 * i][2 * j + 1] += -b; R[2 * i + 1][2 * j + 1] += a - b
    return R
gens_num = [U(1), Dm(zeta, var), Wm(sgn, c)]
gens = [realify(gens_num[0], 1), realify(gens_num[1], 1), realify(gens_num[2], 9)]
N = 2 * n
for i, M in enumerate(gens): pari("h%d = %s / %d" % (i + 1, "[" + ";".join(",".join(map(str, r)) for r in M) + "]", 9 if i == 2 else 1))
Gf = [[0] * N for _ in range(N)]
for i in range(n): Gf[2 * i][2 * i] = 2; Gf[2 * i + 1][2 * i + 1] = 2; Gf[2 * i][2 * i + 1] = -1; Gf[2 * i + 1][2 * i] = -1
setmat("Gf", Gf)
assert pari("vecmin([h1~ * Gf * h1 == Gf, h2~ * Gf * h2 == Gf, h3~ * Gf * h3 == Gf])"), "form not invariant"
pari("hnfq(A) = my(d = denominator(A)); mathnf(d * A) / d")
pari("Lb = matid(%d)" % N)
for it in range(50):
    pari("Ln = hnfq(matconcat([Lb, h1 * Lb, h2 * Lb, h3 * Lb, h1^-1 * Lb, h2^-1 * Lb, h3^-1 * Lb]))")
    if pari("Ln == Lb"): break
    pari("Lb = Ln")
print("closure after", it, "steps; [L : Z^80] = ", pari("factor(1/matdet(Lb))"))
pari("k1 = Lb^-1 * h1 * Lb; k2 = Lb^-1 * h2 * Lb; k3 = Lb^-1 * h3 * Lb; GL = Lb~ * Gf * Lb; GL = GL / content(GL)")
assert pari("denominator(k1) == 1 && denominator(k2) == 1 && denominator(k3) == 1")
pari("U0 = qflllgram(GL); GL = U0~ * GL * U0; k1 = U0^-1 * k1 * U0; k2 = U0^-1 * k2 * U0; k3 = U0^-1 * k3 * U0")
print("det GL =", pari("factor(matdet(GL))"), " diag min", pari("vecmin(vector(#GL, i, GL[i, i]))"), " even:", pari("vecmin(vector(#GL, i, GL[i,i] % 2 == 0))"))
out = {"gens": [getmat("k1"), getmat("k2"), getmat("k3")], "G": getmat("GL"), "variant": list(found), "field_poly": list(F)}
os.makedirs(SCR + "/w81", exist_ok=True)
json.dump(out, open(SCR + "/w81/sl81.json", "w"))
print("wrote", SCR + "/w81/sl81.json")
