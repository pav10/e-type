#!/usr/bin/env python3
"""MW128 dual: L* has Gram G^-1, discriminant group (Z/2)^72 x (Z/4)^24, so 4L* is an integral lattice inside L
with Gram 16 G^-1.  Witness for non-E-type iff min(L) * min(L*) >= 128, i.e. min(4L*) >= 16 * 128/22 = 93.09.
(1) parity: norms on 4L* mod 32 (q(u) = 16 u.u mod 32);  (2) BKZ on 4L* for short vectors.
Saves results/mw128_dual.json."""
import sys, os, json, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.core import pari, bkz_shortest
G = pari(json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "mw128_gram.json")))["G"])
H = 16 * G ** -1
assert pari.denominator(H) == 1
H = pari.mattranspose(pari.qflllgram(H, 1)) * H * pari.qflllgram(H, 1)
d = sorted(int(H[i, i]) for i in range(128))
print("4L*: det 2^%d, LLL diagonal %s ... %s" % (int(pari.valuation(pari.matdet(H), 2)), d[:6], d[-3:]), flush=True)
from collections import Counter
print("basis norms mod 32:", sorted(Counter(int(H[i, i]) % 32 for i in range(128)).items()), flush=True)
out = {}
for blk in (20, 30, 40, 50, 60):
    t0 = time.time(); n, x = bkz_shortest(H, block=blk, target=2)
    print("BKZ-%d on 4L*: shortest found %d  (L*-norm %.4f; product with 22: %.2f)  (%.0fs)" % (blk, n, n / 16, 22 * n / 16, time.time() - t0), flush=True)
    out[blk] = int(n)
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "mw128_dual.json"), "w"))
