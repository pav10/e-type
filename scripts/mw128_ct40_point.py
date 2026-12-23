#!/usr/bin/env python3
"""MW128: build the point of a class-c*t height-40 solution (from mw128_ct40.py) and compute its depth.
x = X/D^2 with X = (c t + p^2) D^2 + c^-2 D'^2;  y = Y/D^3 with Y^2 + D^3 Y = X^3 + (t^65 + a6) D^6 (F2-linear in Y).
<P, Q> = 20 - deg gcd(X - x_Q D^2, Y - y_Q D^3) for minimal (polynomial) Q, checked against pair().
Usage: mw128_ct40_point.py solutions.json  -> prints depth of each solution."""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _gf4096 import mul, inv, pw, root2k, A6
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
def padd(a, b):
    n = max(len(a), len(b)); return [(a[i] if i < len(a) else 0) ^ (b[i] if i < len(b) else 0) for i in range(n)]
def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1) if a and b else []
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y: r[i + j] ^= mul(x, y)
    return r
def pderiv(a): return [a[i] if i % 2 else 0 for i in range(1, len(a))]
def trim(a):
    a = list(a)
    while a and a[-1] == 0: a.pop()
    return a
def build(sol):
    g16 = sol["g16"]; c = inv(pw(g16, 4)); e1, e2, e3, e4 = sol["e"]
    D = [e4, e3, e2, e1, 1]
    p = [0] * 17
    for k, v in sol["p"].items(): p[int(k)] = v
    D2 = pmul(D, D); Dp = pderiv(D)
    X = padd(pmul(padd([0, c], pmul(p, p)), D2), [mul(inv(mul(c, c)), v) for v in pmul(Dp, Dp)])
    D3 = pmul(D2, D); D6 = pmul(D3, D3)
    t65 = [0] * 65 + [1]; t65[0] = A6
    RHS = trim(padd(pmul(pmul(X, X), X), pmul(t65, D6)))
    degY = (len(RHS) - 1) // 2 + 1
    nb = 12 * (degY + 1)
    def L(Y): return trim(padd(pmul(Y, Y), pmul(D3, Y)))
    def tobits(poly):
        v = 0
        for i, a in enumerate(poly): v |= a << (12 * i)
        return v
    cols = []
    for b in range(nb):
        Y = [0] * (degY + 1); Y[b // 12] = 1 << (b % 12); cols.append(tobits(L(Y)))
    target = tobits(RHS)
    piv = {}
    for i, col in enumerate(cols):
        v, comb = col, 1 << i
        for pb in sorted(piv, reverse=True):
            if v >> pb & 1: v ^= piv[pb][0]; comb ^= piv[pb][1]
        if v: piv[v.bit_length() - 1] = (v, comb)
    v, comb = target, 0
    for pb in sorted(piv, reverse=True):
        if v >> pb & 1: v ^= piv[pb][0]; comb ^= piv[pb][1]
    if v: return None
    Y = [(comb >> (12 * i)) & 0xFFF for i in range(degY + 1)]
    assert trim(L(Y)) == RHS
    return trim(X), trim(D2), trim(Y), trim(D3)
if __name__ == "__main__":
    import random, cypari2
    sols = json.load(open(sys.argv[1]))
    if isinstance(sols, dict): sols = sols["solutions"]
    pari = cypari2.Pari(); pari.allocatemem(4 * 10 ** 9)
    pari('read("%s/gp/mw128.gp")' % R)
    # (re)build the 220 points and the basis exactly as mw128_ct32_depth.py does
    src = open(os.path.join(R, "scripts", "mw128_ct32_depth.py")).read()
    setup = src[src.index("NP, seed = 220, 0"):src.index('pari("ffi(n)')]
    exec(setup)
    pari("ffi(n) = sum(i = 0, 11, bittest(n, i) * g^i) + 0*g")
    pari("topol(v) = sum(i = 1, #v, ffi(v[i]) * 't^(i - 1))")
    pari("pvr(P) = vector(#ix, i, 20 - poldegree(gcd(P[1][1] - QX[i] * P[1][2], P[2][1] - QY[i] * P[2][2]), 't))")
    pari("dep(u) = my(k = 0); while (k < 6 && denominator(G * PHI^(-k-1) * u) == 1, k++); k + 1")
    for n, s in enumerate(sols):
        X, D2, Y, D3 = build(s)
        pari("P = [[topol(%s), topol(%s)], [topol(%s), topol(%s)]]" % (X, D2, Y, D3))
        assert int(pari("oncurve(P)")) and int(pari("ht(P)")) == 40
        if n == 0: assert int(pari("my(p = pvr(P)); sum(i = 1, 8, p[i] != pair(P, PTS[ix[i]])) == 0")), "pairing mismatch"
        pari("u = Gi * BBt * mattranspose(pvr(P))"); assert int(pari("denominator(u)")) == 1
        print(n, "height 40, depth", int(pari("dep(u)")), flush=True)
