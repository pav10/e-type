"""k = 5, t in {0, 2}: there T_N = -1 or 7 is a scalar, so for g in C(y) (centraliser of y in Aut K) the operator
g T g^-1 is again admissible, with T_R(R) replaced by g T_R(R).  Hence it suffices to search one Lagrangian S
from each C(y)-orbit.  (The t = 1 rows printed by run() are NOT complete in this mode.)"""
import json, re, sys, collections
import numpy as np
import operator_search as o
from operator_search import pari, M, L, lll_basis, YS, F7_subspaces
CI = 3
txt = open(f'{o.HERE}/centralizer_{CI}.json').read().replace('\\\n', '')
CG = json.loads(re.sub(r'\s+', '', txt))
y = M(YS[CI]['y']); I = pari.matid(12)
R = lll_basis(pari.matkerint((I+y+y*y).mattranspose()).mattranspose())
m = int(pari.matsize(R)[0]); k = m//2
Ri = R**-1 if False else None
def inR(g):  # matrix of x -> x g on R coordinates
    return pari.matsolve(R.mattranspose(), (R*M(g)).mattranspose()).mattranspose()
yR = inR(YS[CI]['y'])
Upi = pari.lift(pari.matimage(pari.Mod(1,7)*((3*pari.matid(m)+yR*yR).mattranspose()))).mattranspose()
Up = np.array(L(Upi), dtype=np.int64)
def coords(rows):   # express rows (mod 7, inside U_pi) in the U_pi basis
    X = pari.lift(pari.matsolve(pari.Mod(1,7)*M(Up.T.tolist()), pari.Mod(1,7)*M(np.array(rows).T.tolist())))
    return np.array(L(X), dtype=np.int64).T
acts = []
for g in CG:
    gR = np.array(L(inR(g)), dtype=np.int64)
    acts.append(coords((Up@gR) % 7))
def rref(A):
    """reduced row echelon form over F_7 (canonical form of the row space)"""
    rows = [[int(x) % 7 for x in r] for r in A]; out = []
    for c in range(k):
        p = next((i for i, r in enumerate(rows) if r[c]), None)
        if p is None: continue
        r = rows.pop(p); inv = pow(r[c], 5, 7); r = [(x*inv) % 7 for x in r]
        rows = [[(a - rr[c]*b) % 7 for a, b in zip(rr, r)] for rr in rows]
        out = [[(a - pr[c]*b) % 7 for a, b in zip(pr, r)] for pr in out] + [r]
    return tuple(tuple(r) for r in out)
subs = [rref(A) for A in F7_subspaces(k)]
index = {s: i for i, s in enumerate(subs)}
assert len(index) == len(subs)
parent = list(range(len(subs)))
def find(a):
    while parent[a] != a:
        parent[a] = parent[parent[a]]; a = parent[a]
    return a
for i, s in enumerate(subs):
    if not s: continue
    S = np.array(s, dtype=np.int64)
    for A in acts:
        j = index[rref((S@A) % 7)]
        a, b = find(i), find(j)
        if a != b: parent[a] = b
orbits = collections.defaultdict(list)
for i in range(len(subs)): orbits[find(i)].append(i)
reps = [list(map(list, subs[min(v)])) for v in orbits.values()]
print(f'{len(subs)} Lagrangians, {len(orbits)} C(y)-orbits, sizes {sorted(len(v) for v in orbits.values())}', flush=True)
o.F7_subspaces = lambda kk: iter(reps)
r = o.run(5)
r = [x for x in r if x['t'] in (0, 2)]
json.dump(r, open(f'{o.HERE}/result_k5_t02.json', 'w'), indent=1)
