import json, sys, numpy as np
from lambda_p import analyse, OP, pari
P = json.load(open(OP/'aut_pairs.json'))
want = {tuple(x) for x in json.load(open(OP.parent/'psl2-7-involution/result_G4.json'))['remaining']}
triples = {(t, d, k) for t, a, b, d, k in want}
res = []
for idx, pp in enumerate(P):
    t, k = pp['t'], pp['k']; d = 12-t-2*k
    if (t, d, k) not in triples: continue
    Yr = np.array(pp['y'], dtype=np.int64); Cr = np.array(pp['c'], dtype=np.int64); I = np.eye(12, dtype=np.int64)
    G = np.array(json.load(open(OP/'gram.json')), dtype=np.int64)
    Tr = Cr@(3*I+Yr) + I + Yr + Yr@Yr
    if not (Tr@G == G@Tr.T).all(): Tr = (3*I+Yr)@Cr + I + Yr + Yr@Yr
    out, _ = analyse(Yr.T.copy(), Tr.T.copy(), deep=False)
    out.update(idx=idx, triple=[t, d, k], expected_rank=t+7*d+8*k)
    print(out, flush=True); res.append(out)
json.dump(res, open('result_aut.json', 'w'), indent=1)
