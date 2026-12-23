#!/usr/bin/env python3
"""MW128: class-c*t height-40 solutions with e1 = sum of poles = 0 (complete for the given g16).
Then g9 = g10 = g5 = 0, p3 = e3 (!= 0 for D squarefree), p5 = e2 e3.  Stage 1a: E25, E19 affine in (g8, e3, g6);
stage 1b: E21 affine in e2; e4 runs over representatives of k / {b^4 + e2 b^2 + e3 b} (translations);
stage 2: E17, E13, E11, E9, E7 affine in (g4, g2, g0); then all conditions re-checked.
Usage: mw128_ct40_e10.py g16 [part nparts] -> results/mw128_ct40_e10_<g16>_<part>.json"""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
args = sys.argv[1:]; sys.argv = sys.argv[:1]
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "mw128_ct40.py")).read(); exec(src[:src.index("G16 = [int(v)")])
g16 = int(args[0]); part, nparts = (int(args[1]), int(args[2])) if len(args) > 2 else (0, 1)
c = inv(pw(g16, 4))
def mk(g8, g6):
    g1 = mul(mul(c, pw(g8, 4)), inv(mul(g16, g16)))
    return {16: g16, 8: g8, 1: g1, 6: g6}
def f1(v):
    g8, e3, g6 = v; xc = xco(c, mk(g8, g6), (0, 0, e3, 0)); return [E(xc, 25), E(xc, 19)]
S = affine_solve(f1, 3)
print("stage 1a:", len(S), flush=True)
t0 = time.time(); out = []; nb = 0
for n, (g8, e3, g6) in enumerate(S):
    if n % nparts != part or e3 == 0: continue
    gp = mk(g8, g6)
    def f2(v):
        xc = xco(c, gp, (0, v[0], e3, 0)); return [E(xc, 21)]
    for (e2,) in affine_solve(f2, 1):
        piv = {}
        for i in range(12):
            b = 1 << i; v = pw(b, 4) ^ mul(e2, mul(b, b)) ^ mul(e3, b)
            for hb in sorted(piv, reverse=True):
                if v >> hb & 1: v ^= piv[hb]
            if v: piv[v.bit_length() - 1] = v
        reps = [0]
        for b in [b for b in range(12) if b not in piv]: reps = reps + [r | (1 << b) for r in reps]
        for e4 in reps:
            nb += 1; e = (0, e2, e3, e4)
            def f3(w):
                gg = dict(gp); gg[4], gg[2], gg[0] = w; xc = xco(c, gg, e)
                return [E(xc, m) for m in (17, 13, 11, 9, 7)]
            for g4, g2, g0 in affine_solve(f3, 3):
                gg = dict(gp); gg[4], gg[2], gg[0] = g4, g2, g0
                if full_check(c, gg, e): out.append({"g16": g16, "p": {str(k): x for k, x in gg.items()}, "e": list(e)})
    if n % 2000 < nparts: print(n, nb, len(out), "%.0fs" % (time.time() - t0), flush=True)
json.dump({"g16": g16, "n_stage1a": len(S), "branches": nb, "solutions": out}, open(R + "/results/mw128_ct40_e10_%d_%d.json" % (g16, part), "w"))
print("done", len(out), "branches", nb)
