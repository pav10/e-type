#!/usr/bin/env python3
"""From the Dieudonne data (results/mw128_dieudonne.json): forced pi-divisibility of the 2-adic orbit pieces of a
point P whose elliptic curve E'' = image(P^dagger) satisfies E''[pi^j] subset Z.

psi = P^dagger restricted to the orbit-o piece; v_w = pi-valuation of psi^*(e_w) in D(E0) (superspecial, F raises
valuation by 1).  F-equivariance: v_{2w} = v_w + 1 - 2 s_w.  Integrality: v_w >= 0.  Depth j: 2 a_w + v_w >= j.
t_o(j) = least k such that depth j forces psi in pi^k * Hom (k measured from the primitive pattern)."""
import json, os
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
d = json.load(open(R + "/results/mw128_dieudonne.json")); N = 65
out = {}
for o in d["orbits"]:
    orb, s, a = o["orbit"], dict(zip(o["orbit"], o["s"])), dict(zip(o["orbit"], o["a"]))
    delta = {orb[0]: 0}
    for w in orb[:-1]: delta[2*w % N] = delta[w] + 1 - 2*s[w]
    assert delta[orb[-1]] + 1 - 2*s[orb[-1]] == 0, "cycle"
    m = min(delta.values())
    t = {j: max(0, max(j - 2*a[w] - delta[w] for w in orb) + m) for j in range(0, 7)}
    prim = [delta[w] - m for w in orb]
    print("%-6s from %2d: primitive valuation pattern %s, a = %s  ->  forced divisibility t(j), j=0..6: %s"
          % (o["kind"], orb[0], prim, [a[w] for w in orb], [t[j] for j in range(7)]))
    out["%s_%d" % (o["kind"], orb[0])] = t
json.dump(out, open(R + "/results/mw128_depth.json", "w"), indent=1)
