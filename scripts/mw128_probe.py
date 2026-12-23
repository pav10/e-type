#!/usr/bin/env python3
"""MW128 dual: fixed sublattices L*^<g> for single elements g = gal^a * (E0-automorphism) * (scaling) * (translation),
built from the generator matrices in results/mw128_gens.json.  For each new fixed sublattice of rank <= RX the
number of vectors of norm <= 5.5 is computed exactly (Fincke-Pohst); a nonzero count kills MW128 as a witness.
usage: mw128_probe.py ntries seed [RX]"""
import sys, os, json, time, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.core import pari
pari.allocatemem(3 * 10 ** 9)
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
nt, seed = int(sys.argv[1]), int(sys.argv[2]); RX = int(sys.argv[3]) if len(sys.argv) > 3 else 48
rng = random.Random(seed)
G = pari(json.load(open(R + "/results/mw128_gram.json"))["G"])
M = {k: pari(v) for k, v in json.load(open(R + "/results/mw128_gens.json")).items() if k != "phi"}
Gi = G ** -1; I = pari.matid(128)
gal = [I]
for _ in range(23): gal.append(gal[-1] * M["gal"])
E0 = [I, M["w"], M["w"] ** 2, M["e1"], M["ew"], M["e1"] * M["w"], M["ew"] * M["w"], -I]
seen = set(); t0 = time.time(); results = []
for it in range(nt):
    a = rng.randrange(24); g = gal[a]; word = "gal^%d" % a
    if rng.random() < 0.7: j = rng.randrange(len(E0)); g = g * E0[j]; word += " E%d" % j
    if rng.random() < 0.5: k = rng.randrange(1, 65); g = g * M["s65"] ** k; word += " s^%d" % k
    if rng.random() < 0.5:
        T = [n for n in ("tr%d" % i for i in range(12)) if rng.random() < 0.5]
        for n in T: g = g * M[n]
        if T: word += " " + "".join(T)
    Mx = (g - I) * Gi; Mx = Mx * pari.denominator(Mx); Ky = pari.matkerint(Mx); r = len(Ky)
    if r == 0 or r > RX: continue
    GF = pari.mattranspose(Ky) * Gi * Ky; dn = pari.denominator(GF); H = GF * dn
    U = pari.qflllgram(H, 1); H = pari.mattranspose(U) * H * U
    key = (r, str(pari.matdet(H)))
    if key in seen: continue
    seen.add(key); t1 = time.time()
    c = int(pari.qfminim(H, int(5.5 * dn), 0, 2)[0])
    res = "vectors of norm <= 5.5: %d" % c
    if r <= 32:
        q = pari.qfminim(H, None, 0, 2); res += ", exact min %s" % (q[1] / dn)
    print("[%s] fixed rank %d, det %s: %s  (%.0fs, total %.0fs)" % (word, r, pari.matdet(GF), res, time.time() - t1, time.time() - t0), flush=True)
    results.append({"word": word, "rank": r, "det": str(pari.matdet(GF)), "count55": c})
    json.dump(results, open(R + "/results/mw128_probe_%d.json" % seed, "w"), indent=0)
    if c: print("*** dual vector of norm <= 5.5: min(L)min(L*) <= 121 ***", flush=True)
