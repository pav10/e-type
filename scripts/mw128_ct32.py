#!/usr/bin/env python3
"""MW128: all points of Selmer class c*t (c != 0) and height 32.  PLAN 8.15: such a point has x = c t + g^2 with
g in k[t] of degree exactly 16, and the Artin-Schreier conditions reduce (scripts/mw128_ct_support.py) to
  g = g16 t^16 + g8 t^8 + g4 t^4 + g2 t^2 + g1 t + g0,  c = g16^-4,
  E33: g1 = c g8^4 / g16^2,     E17: g2 = (c g4^4 + c g16 + g1 g8^2)^2 / g16^2,
  E9 (F2-affine in g4), E5, E3, E1 (F2-affine in g0), Tr(g0^3) = Tr(a6) = 1.
The equations E_m are evaluated directly from the generic formula R(F)_m = sum_k F_{m 2^k}^(1/2^k) (not
hand-simplified); only the elimination order is taken from the support analysis.  Usage:
  mw128_ct32.py [all|reps]   (all: every g16 in k^*; reps: one g16 per orbit of mu_195 and squaring)
Writes results/mw128_ct32_solutions.json (field elements as 12-bit integers in PARI's basis of ffgen(2^12,'a))."""
import sys, os, json, time
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
MOD = 0x1FFF            # a^12 + ... + a + 1  (PARI's ffgen(2^12, 'a) modulus, see gp/mw128.gp)
A6 = (1 << 10) | (1 << 9) | (1 << 5) | (1 << 4) | (1 << 3)
def mul_raw(x, y):
    r = 0
    while y:
        if y & 1: r ^= x
        y >>= 1; x <<= 1
        if x & 0x1000: x ^= MOD
    return r
# a has order 13; find a primitive element for log tables
def powr(x, e):
    r = 1
    while e:
        if e & 1: r = mul_raw(r, x)
        x = mul_raw(x, x); e >>= 1
    return r
for gen in range(2, 4096):
    if all(powr(gen, 4095 // p) != 1 for p in (3, 5, 7, 13)): break
EXP = [0] * 8190; LOG = [0] * 4096
v = 1
for i in range(4095): EXP[i] = EXP[i + 4095] = v; LOG[v] = i; v = mul_raw(v, gen)
def mul(x, y): return 0 if x == 0 or y == 0 else EXP[LOG[x] + LOG[y]]
def inv(x): return EXP[(4095 - LOG[x]) % 4095]
def pw(x, e):            # e may be a "Frobenius" exponent 2^j or its inverse mod 4095
    if x == 0: return 0 if e % 4095 else 1
    return EXP[(LOG[x] * e) % 4095]
def root2k(x, k): return pw(x, pow(2, 12 - (k % 12), 4095)) if k % 12 else x   # x^(1/2^k)
TR = [0] * 4096
for x in range(4096):
    s, y = 0, x
    for _ in range(12): s ^= y; y = mul(y, y)
    TR[x] = s & 1 if s in (0, 1) else None
assert TR[A6] == 1
def Fcoef(xc, n):        # coefficient of t^n in x^3 + t^65 + a6, xc = dict n -> x_n
    s = 0
    for b, xb in xc.items():
        a = n - 2 * b
        if a in xc: s ^= mul(xc[a], mul(xb, xb))
    if n == 65: s ^= 1
    if n == 0: s ^= A6
    return s
def E(xc, m, top=96):
    s, k = 0, 0
    while m * 2 ** k <= top:
        s ^= root2k(Fcoef(xc, m * 2 ** k), k); k += 1
    return s
def xcoefs(c, g):        # g: dict i -> g_i
    xc = {2 * i: mul(gi, gi) for i, gi in g.items() if gi}
    xc[1] = xc.get(1, 0) ^ c
    return {n: v for n, v in xc.items() if v}
def affine_solve(f):     # all u in k with f(u) = 0, f F2-affine
    f0 = f(0); cols = [f(1 << i) ^ f0 for i in range(12)]
    # Gaussian elimination over F2 on 12 columns (bit vectors of length 12)
    piv = {}   # pivot bit -> (vector, combination mask)
    basis_null = []
    for i, col in enumerate(cols):
        v, comb = col, 1 << i
        for pb in sorted(piv, reverse=True):
            if v >> pb & 1: v ^= piv[pb][0]; comb ^= piv[pb][1]
        if v == 0: basis_null.append(comb)
        else:
            hb = v.bit_length() - 1
            # keep reduced: eliminate hb from others not needed for correctness of membership test
            piv[hb] = (v, comb)
    # particular solution of sum u_i col_i = f0
    v, comb = f0, 0
    for pb in sorted(piv, reverse=True):
        if v >> pb & 1: v ^= piv[pb][0]; comb ^= piv[pb][1]
    if v: return []
    sols = [comb]
    for nb in basis_null: sols = sols + [s ^ nb for s in sols]
    return sols
mode = sys.argv[1] if len(sys.argv) > 1 else "reps"
if mode == "all": G16 = range(1, 4096)
elif mode.startswith("list:"): G16 = [int(v) for v in mode[5:].split(",")]
else:
    seen, G16 = set(), []
    mu = [EXP[(4095 // 195) * i] for i in range(195)]
    for x in range(1, 4096):
        if x in seen: continue
        G16.append(x); y = x
        for _ in range(12):
            for u in mu: seen.add(mul(u, y))
            y = mul(y, y)
print("g16 values:", len(G16), flush=True)
sols = []; t0 = time.time(); checked = 0; nsol = [0]; reps = {}
def sqrtk(x): return root2k(x, 1)
F4 = [0, 1, EXP[1365], EXP[2730]]
def canon0(c, g, g0):
    # V = span{ sqrt(c b) + L(b) : b in k } + sqrt(F4) = span over F2; reduce g0 by an echelon basis of V
    def Lb(b): return mul(g[16], pw(b, 16)) ^ mul(g[8], pw(b, 8)) ^ mul(g[4], pw(b, 4)) ^ mul(g[2], mul(b, b)) ^ mul(g[1], b)
    gens = [sqrtk(mul(c, 1 << i)) ^ Lb(1 << i) for i in range(12)] + [sqrtk(f) for f in F4[1:]]
    piv = {}
    for v in gens:
        for hb in sorted(piv, reverse=True):
            if v >> hb & 1: v ^= piv[hb]
        if v: piv[v.bit_length() - 1] = v
    for hb in sorted(piv, reverse=True):
        if g0 >> hb & 1: g0 ^= piv[hb]
    return (g0, len(piv))
for g16 in G16:
    c = inv(pw(g16, 4)); i16 = inv(mul(g16, g16))
    for g8 in range(4096):
        g1 = mul(mul(c, pw(g8, 4)), i16)
        def g2of(g4):
            s = mul(c, pw(g4, 4)) ^ mul(c, g16) ^ mul(g1, mul(g8, g8))
            return mul(mul(s, s), i16)
        def e9(g4):
            g = {16: g16, 8: g8, 4: g4, 2: g2of(g4), 1: g1}
            return E(xcoefs(c, g), 9)
        for g4 in affine_solve(e9):
            g2 = g2of(g4)
            g = {16: g16, 8: g8, 4: g4, 2: g2, 1: g1}
            xc = xcoefs(c, g)
            assert E(xc, 33) == 0 and E(xc, 17) == 0 and E(xc, 65) == 0 and E(xc, 9) == 0
            if E(xc, 5) or E(xc, 3): continue
            def e1(g0):
                gg = dict(g); gg[0] = g0
                return E(xcoefs(c, gg), 1)
            for g0 in affine_solve(e1):
                if TR[pw(g0, 3) ^ A6] != 0: continue          # need Tr(F_0) = Tr(g0^6 + a6) = 0
                gg = dict(g); gg[0] = g0; xc = xcoefs(c, gg)
                assert all(E(xc, m) == 0 for m in range(1, 97, 2))
                nsol[0] += 1
                key = (g16, g8, g4, g2, g1)
                reps.setdefault(key, set()).add(canon0(c, g, g0))
        checked += 1
    print("g16 = %d done (%d x-solutions so far, %d translation classes, %.0fs)" % (g16, nsol[0], sum(len(v) for v in reps.values()), time.time() - t0), flush=True)
out = [{"g16": k[0], "g8": k[1], "g4": k[2], "g2": k[3], "g1": k[4], "g0": v[0], "dimV": v[1]} for k, vs in reps.items() for v in sorted(vs)]
# a translation class (fixed g16..g1) may contain several V-cosets of g0; record all distinct canonical g0
json.dump({"mode": mode, "n_x_solutions": nsol[0], "classes": out}, open(R + "/results/mw128_ct32_%s.json" % mode.replace(":", "_").replace(",", "_"), "w"))
print("x-solutions:", nsol[0], " (g16..g1)-classes:", len(out))
