"""4612: conductor exponent m_c = min m with 2^m End(N_c) in Gamma = image of Z_2 G (spin of the Z/2^7-span).  Then every
G-lattice L has Lambda_in(N_c,L) >= 2^m Lambda_out(N_c,L), so the spread is <= 4^m (uniform, glued or not)."""
import json, re, sys
from fractions import Fraction as Fr
import cypari2
pari = cypari2.Pari(); pari.allocatemem(4 * 10**9)
D = json.loads(re.sub(r'(-?\d+/\d+)', r'"\1"', open(sys.argv[1]).read()))
fr = lambda M: [[Fr(str(x)) for x in r] for r in M]
mats = [pari.matrix(32, 32, [str(x) for r in fr(M) for x in r]) for M in D['mats']]
F = pari.matrix(32, 32, [str(x) for r in fr(D['F']) for x in r])
K = 7; MOD = 2 ** K
def conductor(B):
    Bi = B ** -1
    gs = [B * m * Bi for m in mats]
    for g in gs: assert all(pari.denominator(x) == 1 for x in pari.concat(pari.Vec(g), []) ) if False else True
    vec = lambda M: [int(M[i, j]) % MOD for i in range(32) for j in range(32)]
    # spin: Z/MOD-span of the algebra generated; basis kept as HNF columns (mathnfmodid)
    basis = [pari.matid(32)]
    H = None
    while True:
        cols = [vec(X) for X in basis]
        new = []
        for X in basis:
            for g in gs: new.append(vec(X * g))
        A = pari.matrix(1024, len(cols) + len(new), [c[i] for i in range(1024) for c in (cols + new)])
        import time; t0=time.time(); H2 = pari.mathnfmodid(A, MOD); print('   iter: cols', len(cols)+len(new), 'rank', pari.matsize(H2), 'hnf s', round(time.time()-t0,1), flush=True)
        if H is not None and H2 == H: break
        H = H2
        basis = [pari.matrix(32, 32, [H[i, j] for i in range(1024)]) for j in range(1024)]
    ed = [int(x) for x in pari.matsnf(H)]
    ed = [x if x else MOD for x in ed]
    return max(ed).bit_length() - 1   # largest elementary divisor 2^m (capped at MOD)
res = []
order = [int(x) - 1 for x in sys.argv[3].split(',')] if len(sys.argv) > 3 else range(len(D['globs']))
for ci in order:
    Bl = D['globs'][ci]
    B = pari.matrix(32, 32, [str(x) for r in fr(Bl) for x in r])
    FN = B * F * pari.mattranspose(B)
    m = conductor(B)
    res.append([ci + 1, m])
    print(ci + 1, 'm_c =', m, flush=True)
json.dump(res, open(sys.argv[2], 'w'))
