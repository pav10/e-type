import ast, sys, json
sys.path.insert(0, 'scripts')
import numpy as np, a7_gamma_glue as gg
gg.pari.allocatemem(4 * 10**9)
f, K = sys.argv[1], int(sys.argv[2])
gg.MATS.clear()
for l in open(f):
    k, m = l.strip().split('|', 1); gg.MATS[int(k)] = [np.array(x, dtype=np.int64) for x in ast.literal_eval(m)]
gg.NG = len(gg.MATS[1]); gg.gamma.cache_clear()
for W in (29, 30, 31, 32):
    pieces = tuple(sorted(k for k in gg.MATS if k // 1000 == W))
    single = [gg.m_exp((1,), (pc,), 2, K) for pc in pieces]
    v = gg.m_exp((1,), tuple(pc for pc, s in zip(pieces, single) if s > 0), 2, K) if any(single) else 0
    print(W, 'pieces', pieces, 'single', single, 'v_2 <=', v, flush=True); gg.gamma.cache_clear()
