"""k = 0, glue exponent 2: sigma in Aut(K), T = 4 sigma + 3; Aut(K)-classes of involutions from k0_exp2.g.
For each class: t, q = min(7|x|^2 - (x,Tx)), stage-2 verdict.  Writes data_k0/exp2.json."""
import json, re, numpy as np
import stage1
from operator_search import qmin, M
B = np.array(json.load(open('gram.json')), dtype=np.int64); I = np.eye(12, dtype=np.int64)
reps = json.loads(re.sub(r'\s+', '', open('data_k0/exp2_involutions.json').read()))
out = []
for i, s in enumerate(reps):
    s = np.array(s, dtype=np.int64)
    if not (s@B@s.T == B).all(): s = s.T
    assert (s@B@s.T == B).all() and (s@s == I).all()
    T = 4*s + 3*I; assert (T@B == B@T.T).all()
    t = int(round((np.trace(T)+12)/8)); q = qmin(M(T.tolist()))
    rec = dict(cls=i, t=t, q=q, T=T.tolist())
    if q is not None and q >= 8 and t in (2, 3, 4, 6):
        v7, mp, md = stage1.verdict(I, T); rec.update(primal_le14=mp, dual_le14=md, survives=(mp == 0 and md == 0))
    print({k: v for k, v in rec.items() if k != 'T'}, flush=True); out.append(rec)
json.dump(out, open('data_k0/exp2.json', 'w'))
