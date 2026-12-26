#!/usr/bin/env python3
"""Rank 84 control: Hermitian tensor products over the Eisenstein integers Z[w], K12 (x)_{Z[w]} M7.

K12 = Coxeter-Todd lattice as a Hermitian unimodular Z[w]-lattice of rank 6: {x in Z[w]^6 : x mod 2 in hexacode},
h = (1/2) sum x_i conj(y_i)  (h-minimum 2).  M7 runs over the Hermitian unimodular Z[w]-lattices of rank 7 met by a
random walk of 2-neighbours starting from Z[w]^7 (N = L_v + Z[w] v/2, L_v = {x : h(x, v) in 2 Z[w]}, h(v, v) in 4Z).
The walk only meets lattices with vectors of h-norm 1 (root counts 42 and 6 of the trace lattice), so
min(K12 (x) M7) <= 2 * 2 * 1 = 4 for all of them.  (The extremal 3-modular lattice of rank 14 is not met.)
Trace form (x, y) = Tr h(x, y) = 2 Re h; a Hermitian unimodular lattice has an even 3-modular trace lattice
(dual = (1/sqrt(-3)) L).  The tensor product over Z[w] is Hermitian unimodular of rank 42: even, 3-modular, rank 84.
Checks (exact): even, det 3^42, 3 G^-1 integral and even; explicit split vector x (x) y of norm 2 h(x,x) h(y,y);
BKZ search for anything shorter; number of vectors of norm 2 by enumeration.
usage: r84lit_tensor.py [bkz_block] [seed] [steps]  -> results/r84lit_tensor_K12xM7_gram.json"""
import sys, os, json, random, time
HERE = os.path.dirname(os.path.abspath(__file__))
os.environ.setdefault('R92_SCRATCH', '/tmp/claude-0/s/163932664219/scratchpad/agentU')
sys.path.insert(0, HERE)
from r92_common import pari, setmat, getmat, bkz_vectors
block = int(sys.argv[1]) if len(sys.argv) > 1 else 40
rng = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
pari("setrand(%d)" % (int(sys.argv[2]) + 1 if len(sys.argv) > 2 else 2))
# --- Z[w]^n as Z^(2n): coordinates (a1, b1, ..., an, bn), x_i = a_i + b_i w.  W0 = multiplication by w.
pari("G0(n) = matconcat(matdiagonal(vector(n, i, [2, -1; -1, 2])))")
pari("W0(n) = matconcat(matdiagonal(vector(n, i, [0, -1; 1, -1])))")
pari("hnfq(A) = my(d = denominator(A)); mathnf(d * A) / d")
# --- K12
w = (0, 1); wb = (-1, -1); one = (1, 0); zero = (0, 0); two = (2, 0)
hexa = [[one, zero, zero, one, wb, w], [zero, one, zero, one, w, wb], [zero, zero, one, one, one, one]]
rows = hexa + [[two if j == i else zero for j in range(6)] for i in (3, 4, 5)]
setmat("B12", [[c for z in r for c in z] for r in rows])
pari("B12 = B12~; B12 = matconcat([B12, W0(6) * B12]); GK = B12~ * G0(6) * B12 / 2; WK = B12^-1 * W0(6) * B12")
assert pari("denominator(GK) == 1 && denominator(WK) == 1 && matdet(GK) == 3^6 && WK~ * GK * WK == GK")
mv = pari("qfminim(GK, 4)"); print("K12: det 3^6, min", pari("qfminim(GK)[2]") if False else int(pari("vecmin(vector(12, i, GK[i,i]))")),
      "vectors of norm <= 4:", mv[0], flush=True)
assert int(mv[0]) == 756 and int(pari("qfminim(GK, 2)[1]")) == 0
# --- U7 by neighbour walk
pari("C = matid(14); GG = G0(7); WW = W0(7)")
pari("nbA(C, v) = matrix(2, #C, i, j, if (i == 1, C[,j]~ * GG * v, C[,j]~ * GG * WW * v))")
pari("nb(C, v) = my(K = lift(matker(nbA(C, v) * Mod(1, 2))), Lv = hnfq(matconcat([C * K, 2 * C]))); hnfq(matconcat([Lv, v / 2, WW * v / 2]))")
NSTEP = int(sys.argv[3]) if len(sys.argv) > 3 else 1500
t0 = time.time(); step = 0; found = False; seen = {}; best = None
while step < NSTEP:
    step += 1
    pari("c = vectorv(14, i, random(5) - 2); v = C * c; nv = v~ * GG * v")
    if int(pari("nv")) % 8 != 0 or int(pari("content(c) % 2")) == 0: continue
    pari("C2 = nb(C, v); if (abs(matdet(C2)) != 1, C2 = 0)")
    if pari("C2 == 0"): continue
    pari("C = C2; Gc = C~ * GG * C; U = qflllgram(Gc, 1); C = C * U; Gc = U~ * Gc * U")
    assert pari("denominator(Gc) == 1 && matdet(Gc) == 3^7")
    nroots = int(pari("qfminim(Gc, 2)[1]"))
    seen[nroots] = seen.get(nroots, 0) + 1
    if best is None or nroots < best: best = nroots; pari('Cbest = C; Gbest = Gc')
print("neighbour walk: %d steps, root counts seen %s (%.0fs)" % (step, seen, time.time() - t0), flush=True)
print('fewest roots met:', best)
pari("C = Cbest; GU = Gbest; WU = C^-1 * WW * C")
assert pari("denominator(WU) == 1 && WU~ * GU * WU == GU && WU^2 + WU + 1 == 0")
mu = int(pari('qfminim(GU)[2]')) if False else (2 if best else 4)
print('M7: trace lattice rank 14, det 3^7, min', mu, ', vectors of norm 2:', best)
# --- tensor over Z[w]: generators x_i (x) y_j, Gram = Tr(h1 h2)
pari("hpair(G, W) = my(S = G, T = W~ * G); [(S - T) / 3, -(S + 2 * T) / 3]")      # h(x_i, x_k) = a + b w
pari("h1 = hpair(GK, WK); h2 = hpair(GU, WU)")
assert pari("denominator(h1) == 1 && denominator(h2) == 1")
pari("tg(I, J) = my(i = (I-1) \\ 14 + 1, j = (I-1) % 14 + 1, k = (J-1) \\ 14 + 1, l = (J-1) % 14 + 1, a1 = h1[1][i,k], b1 = h1[2][i,k], a2 = h2[1][j,l], b2 = h2[2][j,l]); 2*a1*a2 - b1*b2 - a1*b2 - a2*b1")
pari("TG = matrix(168, 168, I, J, tg(I, J))")
assert int(pari("matrank(TG)")) == 84
pari("ix = matindexrank(TG)[1]; GB = vecextract(TG, ix, ix); Cc = GB^-1 * vecextract(TG, ix, vector(168, i, i))")
pari("Hh = hnfq(Cc); Hh = Hh[, #Hh - 83 .. #Hh]; G84 = Hh~ * GB * Hh; U = qflllgram(G84, 1); G84 = U~ * G84 * U; Hh = Hh * U")
ev = bool(pari("vecsum(vector(84, i, G84[i,i] % 2)) == 0"))
assert pari("denominator(G84) == 1") and ev and pari("matdet(G84) == 3^42") and pari("denominator(3 * G84^-1) == 1")
assert pari("vecsum(vector(84, i, (3 * G84^-1)[i,i] % 2)) == 0")
print("K12 (x) M7: rank 84, even, det 3^42, 3 G^-1 integral and even (level 3)", flush=True)
# split vector: minimal x in K12 (norm 4), minimal y in M7 (norm mu): norm = Tr(h1(x,x) h2(y,y)) = 4 * mu / 2
pari("x = qfminim(GK, 4, 1)[3][,1]; y = qfminim(GU, %d, 1)[3][,1]; cg = vector(168, I, x[(I-1) \\ 14 + 1] * y[(I-1) %% 14 + 1])~" % mu)
nsplit = int(pari("cg~ * TG * cg")); pari("cb = Hh^-1 * (Cc * cg)"); assert pari("denominator(cb) == 1")
assert int(pari("cb~ * G84 * cb")) == nsplit == 2 * mu
print("explicit split vector x (x) y: norm", nsplit, "(exact, integral coordinates in the stored basis)")
n2 = int(pari("qfminim(G84, 2)[1]")); print("vectors of norm 2 (enumeration):", n2)
G = getmat("G84"); t0 = time.time()
vs = bkz_vectors(G, block)
setmat("Gx", G)
for nr, u in vs[:3]: assert int(pari("(%s) * Gx * (%s)~" % (u, u))) == nr
print("BKZ-%d (%.0fs): shortest norms found" % (block, time.time() - t0), [v[0] for v in vs[:8]])
m = min(nsplit, vs[0][0])
print("min <= %d%s; 3-modular so min * min(L^*) = min^2 / 3 <= %.2f  (needs >= 84)" % (m, " (= 4 exactly: even, no vectors of norm 2)" if n2 == 0 and m == 4 else "", m * m / 3))
json.dump({"name": "K12 (x)_{Z[w]} M7", "rank": 84, "det": "3^42", "min_upper": m, "norm2_vectors": n2, "product_upper": m * m / 3,
           "split_vector": [int(c) for c in pari("cb")], "bkz_block": block, "bkz_norms": [v[0] for v in vs[:8]],
           "walk_root_counts": seen, "M7_roots": best, "G": G}, open(os.path.join(HERE, "..", "results", "r84lit_tensor_K12xM7_gram.json"), "w"))
