#!/usr/bin/env python3
"""Rank 2 over Z[zeta_120]: walk in a genus of Hermitian lattices whose trace lattice has rank 64, det 5^32
(target: min 18).  Start:  'tensor' = E8 (zeta_8 acting) (x)_Z B8 (5-modular rank 8, zeta_15 acting), or
'sum' = two ideal lattices from results/z120_rank1.json (scripts/z120_start.py).
Each step: random neighbour at a degree-one prime above p (default 241); score = (shortest norm found by
BKZ-`block`, confirmed by BKZ-60 when >= 14); annealed acceptance on the score.  Anything with score >= 16 is saved.
usage: z120_walk.py start steps seed [block]"""
import sys, os, json, time, math, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.search import *
from etype import cyc
start = sys.argv[1]; steps = int(sys.argv[2]); seed = int(sys.argv[3]); block = int(sys.argv[4]) if len(sys.argv) > 4 else 40
rng = random.Random(seed); P = int(os.environ.get("P", 241))
pari.allocatemem(2 * 10 ** 9)
def tensor_start():
    pari("bq = bnfinit(polcyclo(24, t), 1); R = ideal_lattices(bq, 1, [Mod(t, bq.pol)^3], 4);")
    E = [(R[2], R[3][0]) for R in pari("R") if pari.matdet(R[2]) == 1 and is_even(R[2])][0]
    pari("bq = bnfinit(polcyclo(15, t), 1); CC = norm_ideals(bq.nf, cm_conj(bq.nf), 5);")
    for k in range(1, int(pari("#CC")) + 1):
        for R in pari("ideal_lattices(bq, CC[%d], [Mod(t, bq.pol)], 4)" % k):
            if pari.matdet(R[2]) == 5 ** 4 and is_even(R[2]) and minimum_exact(R[2]) == 4:
                return pari("kron")(E[0], R[2]), pari("kron")(E[1], R[3][0])
def sum_start():
    bl = load("z120_rank1.json"); a = max(bl, key=lambda b: b["inv"][1])
    return dsum(a["G"], a["G"]), dsum(a["J"], a["J"])
G, Z = lll(*(tensor_start() if start == "tensor" else sum_start()))
assert len(G) == 64 and pari.matdet(G) == 5 ** 32 and is_even(G) and cyc.is_cyc(G, Z, 120)
prs = cyc.deg1_primes(120, P + 1); prs = [q for q in prs if q[0] == P]
def score(G):
    return int(bkz_shortest(G, block=block, target=2)[0])
cur = score(G); best = cur; T = float(os.environ.get("T0", 1.0)); t0 = time.time(); hist = {}
print("start %s: det 5^32, even, zeta_120 acts; shortest found %d; %d primes above %d" % (start, cur, len(prs), P), flush=True)
for it in range(steps):
    p, r = rng.choice(prs)
    R = cyc.neighbour(G, Z, p, r, rng=rng)
    if R is None: continue
    s = score(R[0])
    if s >= 14: s = min(s, int(bkz_shortest(R[0], block=60, target=2)[0]))          # confirm with BKZ-60
    hist[s] = hist.get(s, 0) + 1
    if s >= cur or rng.random() < math.exp((s - cur) / T):
        G, Z = R; cur = s
    if s > best or s >= 16:
        best = max(best, s)
        assert pari.matdet(R[0]) == 5 ** 32 and is_even(R[0]) and cyc.is_cyc(R[0], R[1], 120)
        print("step %d: shortest found %d  (%.0fs)" % (it, s, time.time() - t0), flush=True)
        if s >= 16: save("z120_cand_%s_s%d_%d.json" % (start, seed, it), [{"G": R[0], "J": R[1], "inv": [s]}])
    if it % 50 == 49: print("  step %d: current %d, histogram %s  (%.0fs)" % (it + 1, cur, sorted(hist.items()), time.time() - t0), flush=True)
