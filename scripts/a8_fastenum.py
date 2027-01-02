"""Route A, A8: fast enumeration of admissible 64-dim characters (replaces the DFS of gap/a3_chars64.g, which truncated on 135 tables).
Input: orbit export of gap/a8_export_orbits.g.  Usage: python3 scripts/a8_fastenum.py EXPORT OUT.json
A character is sum_k b_k * (lo_k * psi_k) over rational orbit characters; constraints: degree 64; for every prime-order class
c the fixed dimension sum_k b_k fix_k[c] lies in the allowed set; faithful (intersection of kernels = {1}).
Classes with identical (fix column, allowed set) are merged.  Suffix feasibility: good[k, c, rem, fx] is True iff the
partial state (rem, fx) at orbit k can be completed with orbits k.. to a final fixed dim in the allowed set."""
import sys, ast, time
import numpy as np
N = 64
def parse(fn):
    tabs, cur = [], None
    for l in open(fn).read().replace('\\\n', '').split('\n'):
        f = l.split('|')
        if f[0] == 'TAB':
            cur = dict(name=f[1], order=int(f[2]), q=ast.literal_eval(f[3]), allowed=ast.literal_eval(f[4]), orbs=[]); tabs.append(cur)
        elif f[0] == 'ORB':
            cur['orbs'].append(dict(rep=int(f[1]), deg=int(f[2]), lo=int(f[3]), nor=int(f[4]), fix=ast.literal_eval(f[5]), ker=frozenset(ast.literal_eval(f[6]))))
    return tabs
def enum(tab, cap=10**7, nodecap=10**9):
    orbs = sorted(tab['orbs'], key=lambda x: -x['deg'])
    K = len(orbs)
    cols = {}
    for c in range(len(tab['q'])):
        key = (tuple(o['fix'][c] for o in orbs), tuple(tab['allowed'][c]))
        cols.setdefault(key, c)
    keys = list(cols); C = len(keys)
    FIX = np.array([[k[0][j] for k in keys] for j in range(K)], dtype=np.int64).reshape(K, C)
    ALW = np.zeros((C, 2 * N + 2), dtype=bool)
    for c, k in enumerate(keys): ALW[c, list(k[1])] = True
    # A[c, f, fx] = allowed[c][fx + f]
    idx = np.arange(N + 1)
    A = ALW[:, idx[:, None] + idx[None, :]].astype(np.float32)       # (C, f, fx)
    reach = np.zeros((C, N + 1, N + 1), dtype=bool); reach[:, 0, 0] = True
    good = np.zeros((K + 1, C, N + 1, N + 1), dtype=bool)
    def mkgood(R):
        return np.einsum('crf,cfx->crx', R.astype(np.float32), A) > 0
    good[K] = mkgood(reach)
    for k in range(K - 1, -1, -1):
        d = orbs[k]['deg']; new = reach.copy()
        for b in range(1, N // d + 1):
            for c in range(C):
                s = b * FIX[k, c]
                if s > N: continue
                new[c, b * d:, s:] |= reach[c, :N + 1 - b * d, :N + 1 - s]
        reach = new; good[k] = mkgood(reach)
    sols = []; st = dict(nodes=0, trunc=False)
    b = [0] * K; cr = np.arange(C)
    def rec(k, rem, fx):
        if st['trunc']: return
        st['nodes'] += 1
        if st['nodes'] > nodecap: st['trunc'] = True; return
        if not good[k, cr, rem, fx].all(): return
        if rem == 0:
            ker = frozenset.intersection(*[orbs[j]['ker'] for j in range(K) if b[j]])
            if len(ker) == 1:
                sols.append([(orbs[j]['rep'], b[j]) for j in range(K) if b[j]])
                if len(sols) > cap: st['trunc'] = True
            return
        if k == K: return
        d = orbs[k]['deg']
        for m in range(0, rem // d + 1):
            f2 = fx + m * FIX[k]
            if (f2 > N).any(): break
            b[k] = m; rec(k + 1, rem - m * d, f2)
        b[k] = 0
    sys.setrecursionlimit(20000)
    rec(0, N, np.zeros(C, dtype=np.int64))
    return sols, st['nodes'], st['trunc']
if __name__ == '__main__':
    import json
    out = {}
    for t in parse(sys.argv[1]):
        t0 = time.time(); s, n, tr = enum(t, cap=2 * 10**6, nodecap=2 * 10**8)
        out[t['name']] = dict(order=t['order'], n=len(s), trunc=tr, sols=s)
        print(t['name'], len(s), tr, n, '%.1fs' % (time.time() - t0), flush=True)
    json.dump(out, open(sys.argv[2], 'w'))
    print('total', sum(v['n'] for v in out.values()), 'zero', sum(v['n'] == 0 for v in out.values()), 'trunc', sum(v['trunc'] for v in out.values()))
