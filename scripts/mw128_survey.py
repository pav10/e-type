#!/usr/bin/env python3
"""MW128 dual: random elements g of the automorphism group (words in the generators of results/mw128_gens.json);
for each, the fixed sublattice L*^<g> of the dual.  Rank <= RX: exact test for vectors of norm <= 5.5
(Fincke-Pohst); larger rank: BKZ-40.  A vector of norm <= 5.5 would show min(L) min(L*) <= 121 < 128.
usage: mw128_survey.py nwords seed [RX]"""
import sys, os, json, time, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.core import pari, bkz_shortest
pari.allocatemem(4 * 10 ** 9)
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
nw, seed = int(sys.argv[1]), int(sys.argv[2]); RX = int(sys.argv[3]) if len(sys.argv) > 3 else 40
rng = random.Random(seed)
G = pari(json.load(open(R + "/results/mw128_gram.json"))["G"])
gens = {k: pari(v) for k, v in json.load(open(R + "/results/mw128_gens.json")).items() if k != "phi"}
names = sorted(gens); Gi = G ** -1; I = pari.matid(128)
best = None; seen = set(); t0 = time.time()
for it in range(nw):
    w = [rng.choice(names) for _ in range(rng.randrange(2, 9))]
    g = I
    for n in w: g = g * gens[n]
    Mx = (g - I) * Gi; Mx = Mx * pari.denominator(Mx); Ky = pari.matkerint(Mx)
    r = len(Ky)
    if r == 0 or r > 96: continue
    GF = pari.mattranspose(Ky) * Gi * Ky; dn = pari.denominator(GF); H = GF * dn
    U = pari.qflllgram(H, 1); H = pari.mattranspose(U) * H * U
    key = (r, str(pari.matdet(H)))
    if key in seen: continue
    seen.add(key)
    if r <= RX:
        c = pari.qfminim(H, int(5.5 * dn), 1, 2)[0]
        m = pari.qfminim(H, None, 0, 2)[1] / dn if r <= 24 else None
        res = "vectors of norm <= 5.5: %s%s" % (c, "" if m is None else ", exact min %s" % m)
        found = int(c) > 0
    else:
        n, x = bkz_shortest(H, block=40, target=2); res = "BKZ-40 shortest %s" % (n / dn); found = n / dn <= 5.5
    print("word %s: fixed rank %d, %s  (%.0fs)" % ("".join(w)[:40], r, res, time.time() - t0), flush=True)
    if found:
        print("*** dual vector of norm <= 5.5: MW128 is NOT a witness via L (x) L* ***", flush=True)
