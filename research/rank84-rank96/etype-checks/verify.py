"""Independent certificate checks. No search or floating-point comparisons."""
import json
from collections import Counter
from pathlib import Path
from cypari2 import Pari
p = Pari()
p.allocatemem(512_000_000, silent=True)
root = Path(__file__).parent
totals = Counter()
bounds = {}
assert __debug__, 'Run without -O'

def integer_matrix(a, n):
    assert len(a) == n and all(len(r) == n for r in a)
    assert all(type(x) is int for row in a for x in row)
    return p.matrix(n, n, [x for row in a for x in row])

for path in sorted([*root.glob('cases-*.json'), *root.glob('twisted-*.json')]):
    cases = json.loads(path.read_text())
    counts = Counter()
    for label, row in cases.items():
        assert label == ','.join(map(str,row['exponents']))
        a, x = row['gram'], row['vector']
        n = len(a)
        assert n in (84,96)
        g = integer_matrix(a,n)
        assert g == g.mattranspose() and all(a[i][i]%2 == 0 for i in range(n))
        assert g.qfsign() == [n,0] and g.matdet() == (3**42 if n==84 else 1)
        if n == 84:
            u = integer_matrix(row['dual_map'], n)
            assert abs(u.matdet()) == 1 and u.mattranspose()*g*u*g == 3*p.matid(n)
        assert len(x) == n and all(type(t) is int for t in x)
        v = sum(x[i]*sum(t*y for t,y in zip(r,x)) for i,r in enumerate(a))
        assert row['norm'] == v > 0
        goal = 16 if n == 84 else 10
        counts[v] += 1
        totals[n,'excluded' if v<goal else 'unresolved'] += 1
    print(path.stem, len(cases), dict(sorted(counts.items())), flush=True)
    bounds[path.stem] = dict(sorted(counts.items()))
assert totals
print(totals)
