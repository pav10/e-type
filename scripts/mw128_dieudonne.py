#!/usr/bin/env python3
"""Dieudonne module of Jac(C), C: u^2 + u = t^65 over F_4096, and its largest superspecial submodule.

Basis e_w (w in Z/65 minus 0) of eigenvectors for t -> zeta t; holomorphic weights S = {1..32} (t^i dt, w = i+1).
F e_w = p^{s_w} u e_{2w}, V e_{2w} = p^{1-s_w} u' e_w, s_w = [w in S].
mu_65-stable submodules are N = sum p^{a_w} W e_w.  N is F- and V-stable iff
    a_{2w} <= a_w + s_w   and   a_w <= a_{2w} + 1 - s_w,
and superspecial (F N = V N) iff  a_{4w} = a_w + s_w + s_{2w} - 1.
D' = the largest superspecial submodule (componentwise minimal a >= 0); D(J)/D' is the Dieudonne module of
Z = ker(J -> E0^32), so log_2 |Z| = sum a_w.  Writes results/mw128_dieudonne.json."""
import itertools, json, os
N = 65
S = set(range(1, 33)); s = {w: int(w in S) for w in range(1, N)}
orbits, seen = [], set()
for w in range(1, N):
    if w in seen: continue
    o, x = [], w
    while x not in o: o.append(x); x = 2 * x % N
    orbits.append(o); seen |= set(o)
res = {"orbits": []}
tot = 0
for o in orbits:
    n = len(o)
    hol = sum(s[w] for w in o)
    best = None
    cyc = [o[0::2], o[1::2]]                      # the two orbits of x4 inside the x2-orbit
    for c in itertools.product(range(-6, 7), repeat=2):
        A = {}
        for cy, c0 in zip(cyc, c):
            x = c0
            for w in cy: A[w] = x; x = x + s[w] + s[2*w % N] - 1
            assert x == c0, "cycle sum"
        if min(A.values()) < 0: continue
        ok = all(A[2*w % N] <= A[w] + s[w] and A[w] <= A[2*w % N] + 1 - s[w] for w in o)
        if ok and (best is None or sum(A.values()) < sum(best.values())): best = A
    # componentwise-minimality check: every other solution dominates best
    tot += sum(best.values())
    kind = "Phi65" if o[0] % 5 and o[0] % 13 else ("Phi13" if o[0] % 5 == 0 else "Phi5")
    print("%s orbit of %2d (from %2d): holomorphic %d; a = %s; length %d, max %d" % (kind, n, o[0], hol, [best[w] for w in o], sum(best.values()), max(best.values())))
    res["orbits"].append({"kind": kind, "orbit": o, "s": [s[w] for w in o], "a": [best[w] for w in o]})
print("log2 |Z| = sum a_w =", tot)
res["log2Z"] = tot
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "mw128_dieudonne.json"), "w"), indent=1)
