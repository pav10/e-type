#!/usr/bin/env python3
"""MW128: minima of the sublattices of L* fixed by random totally singular subgroups of the translation group
(extraspecial 2^(1+12); matrices from mw128_shift_group.py).  For each random subgroup of rank r = 2..5 (fixed
sublattice of dimension 128 / 2^r) the exact minimum is computed with qfminim.
Usage: mw128_fixed_shift_sub.py mats.json [trials] [seed] -> results/mw128_fixed_shift_sub.json"""
import sys, os, json, random
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
import cypari2
pari = cypari2.Pari(); pari.allocatemem(4 * 10 ** 9)
mats = json.load(open(sys.argv[1])); trials = int(sys.argv[2]) if len(sys.argv) > 2 else 6; rng = random.Random(int(sys.argv[3]) if len(sys.argv) > 3 else 1)
pari("G = %s; Gi = G^-1" % json.load(open(R + "/results/mw128_gram.json"))["G"])
pari("TS = [%s]" % ", ".join(mats)); pari("MS = vector(12, i, G * TS[i] * Gi)")       # action on L* coordinates
def word(bits): return "*".join("MS[%d]" % (i + 1) for i in range(12) if bits >> i & 1)
out = []
for tr in range(trials):
    gens = []                                   # grow a totally singular subgroup: commuting elements with square 1
    while len(gens) < 5:
        b = rng.randrange(1, 4096); pari("X = %s" % word(b))
        if not int(pari("X^2 == matid(128)")): continue
        if not all(int(pari("X * Y%d == Y%d * X" % (i, i))) for i in range(len(gens))): continue
        pari("Y%d = X" % len(gens)); gens.append(b)
        r = len(gens)
        pari("K = matkerint(matconcat(vector(%d, i, [%s][i] - matid(128))~))" % (r, ", ".join("Y%d" % i for i in range(r))))
        d = int(pari("#K"))
        if d == 0 or d == 128 >> (r - 1): gens.pop(); continue       # dependent (mod centre) or contains -1
        if r == 1: continue
        pari("Gf = mattranspose(K) * Gi * K; Dg = denominator(Gf); Gz = Gf * Dg; Ul = qflllgram(Gz); Gz = mattranspose(Ul) * Gz * Ul; q = qfminim(Gz, , 1)")
        rec = {"generators (bitmasks of z^i)": list(gens), "dim": d, "min": int(pari("q[2]")) / int(pari("Dg")), "count": int(pari("q[1]"))}
        out.append(rec); print(rec, flush=True); json.dump(out, open(R + "/results/mw128_fixed_shift_sub.json", "w"), indent=0)
json.dump(out, open(R + "/results/mw128_fixed_shift_sub.json", "w"), indent=0)
