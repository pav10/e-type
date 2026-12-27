"""k = 0 (y trivial on K, T = 8E - 1 on all of K): existence for t = 3, 5 from orthogonal frames.
If N1 is spanned by t mutually orthogonal minimal vectors v_i of K (norm 4), then 8E = sum_i 2 (., v_i) v_i is integral,
so T = 8E - 1 is an admissible operator; it remains to check q(x) = 7|x|^2 - (x,Tx) >= 8 off the 7-eigenspace.
Aut(K) is transitive on minimal vectors, so we fix v_1 and search orthogonal extensions (greedy over all choices)."""
import json, itertools, collections, sys
import numpy as np
import operator_search as o
from operator_search import pari, M, L, Bm, qmin, short
B = np.array(json.load(open(f'{o.HERE}/gram.json')), dtype=np.int64)
S = np.array(short(Bm, 4), dtype=np.int64); S = S[np.einsum('ij,jk,ik->i', S, B, S) == 4]
S = np.vstack([S, -S]); IP = S@B@S.T
print(len(S), 'minimal vectors')
def frames(t):
    """all t-sets of pairwise orthogonal minimal vectors containing S[0], up to sign, as index tuples"""
    out = []
    def rec(ch, cand):
        if len(ch) == t: out.append(tuple(ch)); return
        for j in cand:
            if j > ch[-1] and S[j][np.nonzero(S[j])[0][0]] > 0:
                rec(ch + [j], [c for c in cand if IP[j, c] == 0])
    rec([0], [c for c in range(len(S)) if IP[0, c] == 0])
    return out
if __name__ == "__main__":
  for t in [int(a) for a in sys.argv[1:]] or [3, 5]:
      F = frames(t); res = collections.Counter(); best = None
      for f in F[:4000]:
          V = S[list(f)]
          E8 = 2*sum(np.outer(B@v, v) for v in V)       # x -> 8 E x  (row convention: x @ E8)
          T = M((E8 - np.eye(12, dtype=np.int64)).tolist())
          assert T*Bm == Bm*T.mattranspose()
          q = qmin(T); res[q] += 1
          if q >= 8 and best is None: best = f
      print(f't={t}: {len(F)} orthogonal frames through a fixed minimal vector; tested {min(len(F),4000)}; q-min distribution {dict(sorted(res.items()))}; example {best}')
