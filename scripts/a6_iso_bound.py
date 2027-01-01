"""Isotypic bound: for each normalised q-adic lattice L (gap/a6_iso_bfs.g), B(L) = (4/3) min_c gamma'(N_c)^2 [Lout:Lin](c).
A character 2*chi is impossible for the target (min L * min L^# >= 18 * 18/5) if max_L B(L) < 324/5."""
import sys, ast
from fractions import Fraction as Fr
sys.argv = sys.argv[:2] + ['x']
tag = sys.argv[1]
exec(open('scripts/a6_lattice_graph.py').read().replace("if __name__ == '__main__':", "if False:"))
pari.allocatemem(2 * 10**9)
txt = open('results/a6_iso_%s_classes.txt' % tag).read().split(':=', 1)[1].strip().rstrip(';')
FNs = ast.literal_eval(txt.replace('\n', ''))
def inv(FN):
    n = len(FN); M = pari.matrix(n, n, [str(x) for r in FN for x in r]); I = pari.matsolve(M, pari.matid(n))
    return [[Fr(str(I[i, j])) for j in range(n)] for i in range(n)]
gam = []
for FN in FNs:
    FN = [[Fr(str(x)) for x in r] for r in FN]
    gam.append(exact_min(FN)[0] * exact_min(inv(FN))[0])
print('gamma\'^2 of classes:', [str(g) for g in gam])
worst = None; rows = []
for line in open('results/a6_iso_%s_spreads.txt' % tag):
    lev, s = ast.literal_eval(line.strip())
    s = [Fr(str(x)) for x in s]
    b = Fr(4, 3) * min(g * x for g, x in zip(gam, s))
    rows.append((lev, b, s))
    if worst is None or b > worst[1]: worst = (lev, b, s)
print('lattices', len(rows), ' worst bound', worst[1], float(worst[1]), 'at level', worst[0], 'spreads', [str(x) for x in worst[2]])
print('target needs', Fr(324, 5), '->', 'IMPOSSIBLE' if worst[1] < Fr(324, 5) else 'not decided')
