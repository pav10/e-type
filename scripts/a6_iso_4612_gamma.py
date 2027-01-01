import json, re, sys
from fractions import Fraction as Fr
sys.path.insert(0, '/home/user/e-type/scripts')
import a6_lattice_graph as g
D = json.loads(re.sub(r'(-?\d+/\d+)', r'"\1"', open(sys.argv[1]).read()))
fr = lambda M: [[Fr(str(x)) for x in r] for r in M]
F = fr(D['F']); out = []
for ci, B in enumerate(D['globs']):
    B = fr(B); FN = g.matmul(g.matmul(B, F), g.tr(B))
    n = len(FN)
    Mi = g.pari.matrix(n, n, [str(x) for r in FN for x in r]) ** -1
    FNi = [[Fr(str(Mi[i, j])) for j in range(n)] for i in range(n)]
    m1 = g.exact_min(FN)[0]; m2 = g.exact_min(FNi)[0]
    out.append([str(m1), str(m2), str(m1 * m2)])
    print(ci + 1, 'min N', m1, 'min N#', m2, "gamma'^2", m1 * m2, flush=True)
json.dump(out, open(sys.argv[2], 'w'))
