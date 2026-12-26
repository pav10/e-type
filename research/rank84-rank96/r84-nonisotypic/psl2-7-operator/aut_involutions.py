"""Existence side of step B: for y of order 3 in Aut(K) and an involution c in Aut(K) with c y c = y^-1,
   T = c(3+y) + (1+y+y^2) is integral, self-adjoint, T y = y^-1 T, with T = 7 / -1 on the c = +1 / -1 parts of K^y and
   T^2 = 7 on the y-moving part (there c(3+y) has square (3+y^-1)(3+y) = 7).  t = rank of K^y cap ker(c-1).
   Reads aut_pairs.json (from aut_pairs.g) and prints t, k and the minimum of q(x) = 7|x|^2 - (x,Tx) off the 7-space."""
import json, re, collections
import operator_search as o
from operator_search import pari, M, Bm, qmin
P = json.load(open(f'{o.HERE}/aut_pairs.json'))
I = pari.matid(12); best = {}
for pp in P:
    y = M(pp['y']); c = M(pp['c'])
    T = c*(3*I+y) + I + y + y*y
    if not (T*Bm == Bm*T.mattranspose()): T = (3*I+y)*c + I + y + y*y
    assert T*Bm == Bm*T.mattranspose() and y*T == T*y*y and pari.denominator(T) == 1
    k = pp['k']; t = pp['t']; q = qmin(T)
    print(f'k={k} t={t} d={12-2*k-t}  q-min {q}')
    key = (t, 12-2*k-t, k)
    if q is not None: best[key] = max(best.get(key, 0), q)
print('best q-min per triple (t,d,k):', dict(sorted(best.items())))
