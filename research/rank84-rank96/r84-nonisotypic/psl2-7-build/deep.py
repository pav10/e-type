"""Exact check: count the vectors of norm <= 14 in Lambda_P for one Aut(K)-involution datum (index into aut_pairs.json).
Also records the exact minimum (up to 30) and the number of minimal vectors."""
import json, sys, time, numpy as np
from lambda_p import analyse, OP, pari
idx = int(sys.argv[1])
pp = json.load(open(OP/'aut_pairs.json'))[idx]
G = np.array(json.load(open(OP/'gram.json')), dtype=np.int64); I = np.eye(12, dtype=np.int64)
Yr = np.array(pp['y'], dtype=np.int64); Cr = np.array(pp['c'], dtype=np.int64)
Tr = Cr@(3*I+Yr) + I + Yr + Yr@Yr
if not (Tr@G == G@Tr.T).all(): Tr = (3*I+Yr)@Cr + I + Yr + Yr@Yr
t0 = time.time()
out, Bl = analyse(Yr.T.copy(), Tr.T.copy())
Bl = pari.qflllgram(Bl, 3) if False else Bl
c14 = pari.qfminim(Bl, 14, 0)
out['vectors_norm_le_14'] = int(c14[0])
if int(c14[0]) == 0:
    for b in (16, 18, 20, 22, 24, 26, 28, 30):
        cb = pari.qfminim(Bl, b, 0)
        if int(cb[0]):
            out['min'] = int(cb[1]); out['count_at_min_or_below'] = int(cb[0]); break
out.update(idx=idx, triple=[pp['t'], 12-pp['t']-2*pp['k'], pp['k']], seconds=round(time.time()-t0, 1))
print(json.dumps(out), flush=True)
json.dump(out, open(f'deep_{idx}.json', 'w'))
