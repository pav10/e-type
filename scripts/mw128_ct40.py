#!/usr/bin/env python3
"""MW128: all points of Selmer class c*t of height 40, i.e. x = c t + g^2 with
g = p(t) + c^-1 D'/D, D squarefree of degree 4 (PLAN 8.15), p in span{t^16,t^10,t^9,t^8,t^6,t^5,t^4,t^2,t,1}.
Conditions: (i) at infinity, R(F)_m = sum_k F_{m 2^k}^(1/2^k) = 0 for every odd m, where F_n are the Laurent
coefficients at infinity of F = x^3 + t^65 + a6, and the tail of g is g_{-k} = p_{k-1}/c (power sums of the poles);
(ii) Tr F_0 = 0; (iii) at the poles, D | (D^[2])^2 + c^2 Psi D'^2 with Psi = p^8 + p^2 + c^4 t^4 + c t + p'^4/c^4.
Translations t -> t + b (which preserve depth) move e2 to e2 + b e1: for e1 != 0 we take e2 = 0; for e1 = 0, e4 is
reduced modulo the image of b -> b^4 + e2 b^2 + e3 b.  g16 runs over orbit representatives of mu_195 x Gal.
Elimination order (from mw128_ct_support_tail.py): E41,E37,E27 -> g10,g5,g9 (from g16,e1); E15 tests e1;
E33 -> g1; E25,E19 affine in (e3,g6); E21 affine in e4 (e2 when e1 = 0); E17,E13,E11,E9,E7 affine in (g4,g2,g0);
then everything is tested.  Usage: mw128_ct40.py [g16 list, default the 6 reps].  Writes results/mw128_ct40.json."""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
from _gf4096 import mul, inv, pw, root2k, sqrtk, TR, A6, EXP, LOG
TAILK = 40
def psums(e):            # e = (e1, e2, e3, e4) -> p_0..p_TAILK (char 2 Newton identities)
    e1, e2, e3, e4 = e
    p = [0] * (TAILK + 1)
    p[1] = e1; p[2] = mul(e1, e1); p[3] = mul(e1, p[2]) ^ mul(e2, p[1]) ^ e3
    p[4] = mul(e1, p[3]) ^ mul(e2, p[2]) ^ mul(e3, p[1])
    for k in range(5, TAILK + 1): p[k] = mul(e1, p[k-1]) ^ mul(e2, p[k-2]) ^ mul(e3, p[k-3]) ^ mul(e4, p[k-4])
    return p
def xco(c, gp, e):       # Laurent coefficients of x at infinity: dict n -> x_n
    ic = inv(c); p = psums(e)
    g = dict(gp)
    for k in range(2, TAILK + 1): g[-k] = mul(ic, p[k - 1])
    xc = {}
    for i, v in g.items():
        if v: xc[2 * i] = mul(v, v)
    xc[1] = xc.get(1, 0) ^ c
    return {n: v for n, v in xc.items() if v}
def Fco(xc, n):
    s = 0
    for b, xb in xc.items():
        a = n - 2 * b
        if a in xc: s ^= mul(xc[a], mul(xb, xb))
    if n == 65: s ^= 1
    if n == 0: s ^= A6
    return s
def E(xc, m):
    s, k = 0, 0
    while m * 2 ** k <= 96:
        s ^= root2k(Fco(xc, m * 2 ** k), k); k += 1
    return s
def affine_solve(f, nvars):  # f: tuple of 12*nvars bits -> list of field elements (equations); F2-affine
    nb = 12 * nvars
    def ev(bits):
        vals = [(bits >> (12 * i)) & 0xFFF for i in range(nvars)]
        out = 0
        for j, y in enumerate(f(vals)): out |= y << (12 * j)
        return out
    f0 = ev(0); cols = [ev(1 << i) ^ f0 for i in range(nb)]
    piv = {}; null = []
    for i, col in enumerate(cols):
        v, comb = col, 1 << i
        for pb in sorted(piv, reverse=True):
            if v >> pb & 1: v ^= piv[pb][0]; comb ^= piv[pb][1]
        if v == 0: null.append(comb)
        else: piv[v.bit_length() - 1] = (v, comb)
    v, comb = f0, 0
    for pb in sorted(piv, reverse=True):
        if v >> pb & 1: v ^= piv[pb][0]; comb ^= piv[pb][1]
    if v: return []
    if len(null) > 16: raise RuntimeError("solution space too large: %d" % len(null))
    sols = [comb]
    for nb_ in null: sols = sols + [s ^ nb_ for s in sols]
    res = [[(s >> (12 * i)) & 0xFFF for i in range(nvars)] for s in sols]
    # affinity check on the solutions
    for r in res: assert all(y == 0 for y in f(r)), "non-affine system"
    return res
# polynomials over k as lists (index = degree)
def padd(a, b):
    n = max(len(a), len(b)); return [(a[i] if i < len(a) else 0) ^ (b[i] if i < len(b) else 0) for i in range(n)]
def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1) if a and b else []
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y: r[i + j] ^= mul(x, y)
    return r
def pmod(a, m):         # m monic
    a = list(a); dm = len(m) - 1
    for i in range(len(a) - 1, dm - 1, -1):
        q = a[i]
        if q:
            for j in range(dm + 1): a[i - dm + j] ^= mul(q, m[j])
    return a[:dm] + [0] * max(0, dm - len(a))
def pderiv(a): return [a[i] if i % 2 else 0 for i in range(1, len(a))]
def hasse2(a): return [a[k] if (k * (k - 1) // 2) % 2 else 0 for k in range(2, len(a))]
def pgcd_is1(a, b):
    def trim(x):
        while x and x[-1] == 0: x = x[:-1]
        return x
    a, b = trim(a), trim(b)
    while b:
        lb = inv(b[-1]); bm = [mul(lb, v) for v in b]
        a, b = b, trim(pmod(a, bm))
    return len(a) == 1
def pole_ok(c, gp, e):
    D = [e[3], e[2], e[1], e[0], 1]                 # t^4 + e1 t^3 + e2 t^2 + e3 t + e4
    Dp = pderiv(D)
    if not pgcd_is1(D, Dp): return False
    p = [gp.get(i, 0) for i in range(17)]
    pm = pmod(p, D)
    def ppow2(a, k):                                 # a^(2^k) mod D
        for _ in range(k): a = pmod(pmul(a, a), D)
        return a
    pp = pmod(pderiv(p) or [0], D)
    Psi = padd(padd(ppow2(pm, 3), ppow2(pm, 1)), padd(pmod([0, 0, 0, 0, pw(c, 4)], D), [0, c]))
    Psi = padd(Psi, [mul(v, inv(pw(c, 4))) for v in ppow2(pp, 2)])
    H = hasse2(D)
    lhs = padd(pmod(pmul(H, H), D), pmod(pmul([mul(mul(c, c), v) for v in Psi], pmod(pmul(Dp, Dp), D)), D))
    return all(v == 0 for v in pmod(lhs, D))
def cube_roots(a):
    if a == 0: return [0]
    la = LOG[a]
    if la % 3: return []
    r = EXP[la // 3]; w = EXP[1365]
    return [r, mul(r, w), mul(r, mul(w, w))]
def full_check(c, gp, e):
    xc = xco(c, gp, e)
    if any(E(xc, m) for m in range(1, 97, 2)): return False
    if TR[Fco(xc, 0)] != 0: return False
    return pole_ok(c, gp, e)
G16 = [int(v) for v in sys.argv[1].split(",")] if len(sys.argv) > 1 else [1, 3, 7, 11, 15, 31]
sols = []; t0 = time.time(); stats = {"e1_pass_E15": 0, "branches": 0}
for g16 in G16:
    c = inv(pw(g16, 4)); i16_6 = inv(pw(g16, 6)); g16_6 = pw(g16, 6)
    for e1 in range(4096):
        for g9 in cube_roots(mul(g16_6, pw(e1, 4))):
            g10 = root2k(mul(g9, g16_6), 2); g5 = mul(pw(g9, 4), i16_6)
            base = {16: g16, 10: g10, 9: g9, 5: g5}
            xc = xco(c, base, (e1, 0, 0, 0))
            if any(E(xc, m) for m in (41, 37, 27, 29, 23, 15)): continue
            stats["e1_pass_E15"] += 1; print("  e1 = %d passes (g9 = %d), %.0fs" % (e1, g9, time.time() - t0), flush=True)
            for g8 in range(4096):
                g1 = mul(mul(c, pw(g8, 4)), inv(mul(g16, g16)))
                gp1 = dict(base); gp1[8] = g8; gp1[1] = g1
                if e1:
                    # unknowns (e3, g6), e2 = 0, e4 dummy 0 (E25, E19 involve only p3-powers)
                    def f1(v):
                        gg = dict(gp1); gg[6] = v[1]; xc = xco(c, gg, (e1, 0, v[0], 0)); return [E(xc, 25), E(xc, 19)]
                    for e3, g6 in affine_solve(f1, 2):
                        gp2 = dict(gp1); gp2[6] = g6
                        def f2(v):
                            xc = xco(c, gp2, (e1, 0, e3, v[0])); return [E(xc, 21)]
                        for (e4,) in affine_solve(f2, 1):
                            stats["branches"] += 1
                            e = (e1, 0, e3, e4)
                            def f3(v):
                                gg = dict(gp2); gg[4], gg[2], gg[0] = v; xc = xco(c, gg, e)
                                return [E(xc, m) for m in (17, 13, 11, 9, 7)]
                            for g4, g2, g0 in affine_solve(f3, 3):
                                gg = dict(gp2); gg[4], gg[2], gg[0] = g4, g2, g0
                                if full_check(c, gg, e): sols.append({"g16": g16, "p": {str(k): v for k, v in gg.items()}, "e": list(e)})
                else:
                    def f1(v):
                        gg = dict(gp1); gg[6] = v[1]; xc = xco(c, gg, (0, 0, v[0], 0)); return [E(xc, 25), E(xc, 19)]
                    for e3, g6 in affine_solve(f1, 2):
                        if e3 == 0: continue                    # D would not be squarefree
                        gp2 = dict(gp1); gp2[6] = g6
                        def f2(v):
                            xc = xco(c, gp2, (0, v[0], e3, 0)); return [E(xc, 21)]
                        for (e2,) in affine_solve(f2, 1):
                            # e4 modulo the image of b -> b^4 + e2 b^2 + e3 b
                            img = set()
                            gens = [pw(1 << i, 4) ^ mul(e2, mul(1 << i, 1 << i)) ^ mul(e3, 1 << i) for i in range(12)]
                            piv = {}
                            for v in gens:
                                for hb in sorted(piv, reverse=True):
                                    if v >> hb & 1: v ^= piv[hb]
                                if v: piv[v.bit_length() - 1] = v
                            free = [b for b in range(12) if b not in piv]
                            reps = [0]
                            for b in free: reps = reps + [r | (1 << b) for r in reps]
                            for e4 in reps:
                                stats["branches"] += 1
                                e = (0, e2, e3, e4)
                                def f3(v):
                                    gg = dict(gp2); gg[4], gg[2], gg[0] = v; xc = xco(c, gg, e)
                                    return [E(xc, m) for m in (17, 13, 11, 9, 7)]
                                for g4, g2, g0 in affine_solve(f3, 3):
                                    gg = dict(gp2); gg[4], gg[2], gg[0] = g4, g2, g0
                                    if full_check(c, gg, e): sols.append({"g16": g16, "p": {str(k): v for k, v in gg.items()}, "e": list(e)})
        if e1 % 512 == 511: print("g16 %d e1 <= %d: e1-branches passing E15 %d, branches %d, solutions %d (%.0fs)" % (g16, e1, stats["e1_pass_E15"], stats["branches"], len(sols), time.time() - t0), flush=True)
    print("g16 = %d done: %d solutions (%.0fs)" % (g16, len(sols), time.time() - t0), flush=True)
json.dump({"g16": G16, "stats": stats, "solutions": sols}, open(R + "/results/mw128_ct40%s.json" % ("" if len(sys.argv) == 1 else "_" + sys.argv[1].replace(",", "_")), "w"))
print("total:", len(sols), stats)
