#!/usr/bin/env python3
"""MW128: all class-c*t height-40 solutions in one slice (g16, e1, g9), e1 != 0, e2 = 0 (translation-normalised).
Stage 1: E25, E19, E21 are jointly F2-affine in (g8, e3, g6, e4) -> affine space S (2^16 points in the slices tried).
Stage 2: E17, E13, E11, E9, E7 affine in (g4, g2, g0); then every condition is re-checked.
Usage: mw128_ct40_slice.py g16 e1 g9 part nparts  -> results/mw128_ct40_slice_<g16>_<e1>_<part>.json"""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
args = sys.argv[1:]; sys.argv = sys.argv[:1]
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "mw128_ct40.py")).read(); exec(src[:src.index("G16 = [int(v)")])
g16, e1, g9, part, nparts = map(int, args)
c = inv(pw(g16, 4)); i16_6 = inv(pw(g16, 6)); g16_6 = pw(g16, 6)
assert mul(g9, mul(g9, g9)) == mul(g16_6, pw(e1, 4)) and e1 != 0
g10 = root2k(mul(g9, g16_6), 2); g5 = mul(pw(g9, 4), i16_6)
def stage1(v):
    g8, e3, g6, e4 = v
    g1 = mul(mul(c, pw(g8, 4)), inv(mul(g16, g16)))
    return {16: g16, 10: g10, 9: g9, 5: g5, 8: g8, 1: g1, 6: g6}, (e1, 0, e3, e4)
def f(v):
    gg, e = stage1(v); xc = xco(c, gg, e); return [E(xc, 25), E(xc, 19), E(xc, 21)]
S = affine_solve(f, 4)
t0 = time.time(); out = []
for n, v in enumerate(S):
    if n % nparts != part: continue
    gp2, e = stage1(v)
    def f3(w):
        gg = dict(gp2); gg[4], gg[2], gg[0] = w; xc = xco(c, gg, e)
        return [E(xc, m) for m in (17, 13, 11, 9, 7)]
    for g4, g2, g0 in affine_solve(f3, 3):
        gg = dict(gp2); gg[4], gg[2], gg[0] = g4, g2, g0
        if full_check(c, gg, e): out.append({"g16": g16, "p": {str(k): x for k, x in gg.items()}, "e": list(e)})
    if n % 4000 < nparts: print(n, len(out), "%.0fs" % (time.time() - t0), flush=True)
json.dump({"slice": [g16, e1, g9], "n_stage1": len(S), "solutions": out}, open(R + "/results/mw128_ct40_slice_%d_%d_%d.json" % (g16, e1, part), "w"))
print("done", len(out))
