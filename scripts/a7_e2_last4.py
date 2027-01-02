"""Route A, A7: the last four (2^(1+6)_-.2^4.A5: 4600, 4603, 4606, 4609; character 32 + 16 + 10 + 5' + lambda, 5' = lambda (x) chi5).
V_S = V_lambda + V_5' is the lambda|_Q-isotypic part for Q = O_2 (order 2048); (1/|Q|) sum lambda(q)^-1 q is p-integral for odd p,
so H_S is a 2-group.  |H_S| <= h_lambda |H_5'| <= 2^3 * 2^(5 v), v = exact v_2(5', rest) = 2 (computed here), so |H_S| <= 2^13,
and the split criterion at d = 6 needs |H| >= 12755.  Mode 'six' computes v_2(V_S, rest) (= 3, not needed for the kill)."""
import sys
MODE = sys.argv[1] if len(sys.argv) > 1 else 'five'
import ast, sys, time
sys.path.insert(0, 'scripts')
import numpy as np, a7_gamma_glue as gg
gg.pari.allocatemem(4 * 10**9)
gg.MATS.clear()
for l in open('research/rank84-rank96/routeA/a7_86/mats_e2.txt'):
    k, m = l.strip().split('|', 1); gg.MATS[int(k)] = [np.array(x, dtype=np.int64) for x in ast.literal_eval(m)]
gg.NG = len(gg.MATS[1]); gg.gamma.cache_clear()
cases5 = {4600: ((5,), (1, 25, 46, 56)), 4603: ((17,), (13, 25, 46, 56)), 4606: ((5,), (1, 25, 47, 56)), 4609: ((17,), (13, 25, 47, 56))}
cases6 = {4600: ((1, 5), (25, 46, 56)), 4603: ((13, 17), (25, 46, 56)), 4606: ((1, 5), (25, 47, 56)), 4609: ((13, 17), (25, 47, 56))}
cases = cases5 if MODE == 'five' else cases6
for i, (S, R) in cases.items():
    t = time.time()
    single = {W: gg.m_exp(S, (W,), 2, 13) for W in R}
    Reff = tuple(W for W in R if single[W] > 0)
    v = gg.m_exp(S, Reff, 2, 13) if Reff else 0
    odd = {p: gg.m_exp(S, R, p, 1) for p in (3, 5)}
    print(i, 'S', S, 'pairwise v2', single, 'exact v2', v, 'v3,v5', odd, '%.0fs' % (time.time() - t), flush=True)
