"""4612: for class c (argv[1]) compute Gamma = image of Z_2 G in End(N_c) (mod 2^7) and the layers Tbar_j = ((Gamma cap 2^j R)/2^j) mod 2
in M_32(F_2), j = 0..3.  Writes the layers and the mod-2 generators to the scratch pickle used by a6_iso_4612_exclude.py."""
import json, re, sys, pickle, gzip
from fractions import Fraction as Fr
import cypari2
pari = cypari2.Pari(); pari.allocatemem(6 * 10**9)
D = json.loads(re.sub(r'(-?\d+/\d+)', r'"\1"', gzip.open('research/rank84-rank96/routeA/a6_iso_4612_classes.json.gz', 'rt').read()))
fr = lambda M: [[Fr(str(x)) for x in r] for r in M]
mats = [pari.matrix(32, 32, [str(x) for r in fr(M) for x in r]) for M in D['mats']]
ci = int(sys.argv[1]) - 1
B = pari.matrix(32, 32, [str(x) for r in fr(D['globs'][ci]) for x in r]); Bi = B ** -1
gs = [B * m * Bi for m in mats]
MOD = 2 ** 7
vec = lambda M: [int(M[i, j]) % MOD for i in range(32) for j in range(32)]
basis = [pari.matid(32)]; H = None
while True:
    cols = [vec(X) for X in basis] + [vec(X * g) for X in basis for g in gs]
    H2 = pari.mathnfmodid(pari.matrix(1024, len(cols), [c[i] for i in range(1024) for c in cols]), MOD)
    if H is not None and H2 == H: break
    H = H2; basis = [pari.matrix(32, 32, [H[i, j] for i in range(1024)]) for j in range(1024)]
# layers: T_j = {y : 2^j y in Gamma}; Gamma contains 8R.  Tbar_j = (Gamma cap 2^j R)/2^j mod 2.
layers = {}
for j in range(4):
    K = pari.matkermod(H, 2 ** j) if j > 0 else pari.matid(1024)
    Tj = pari.concat((H * K) / 2 ** j, H) if j > 0 else H
    Tb = pari.matimagemod(pari.Mod(1,1)*0 + Tj, 2) if False else None
    M2 = pari.matrix(1024, pari.matsize(Tj)[1], [int(Tj[i, k]) % 2 for i in range(1024) for k in range(pari.matsize(Tj)[1])])
    img = pari.matimagemod(M2, 2)
    layers[j] = [[int(img[i, k]) for i in range(1024)] for k in range(pari.matsize(img)[1])]
    print('class', ci + 1, 'dim Tbar_%d =' % j, len(layers[j]), flush=True)
gens2 = [[[int(g[i, k]) % 2 for k in range(32)] for i in range(32)] for g in gs]
pickle.dump({'layers': layers, 'gens2': gens2}, open('/tmp/claude-0/s/163932664219/scratchpad/a8/layers_%d.pkl' % (ci + 1), 'wb'))
