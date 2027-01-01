"""Exact ZG-annihilator glue exponent: for constituent sets S (sub) and R (rest), Gamma = image of Z_p G in
End(V_S) + End(V_R) (one block per distinct constituent), J_S = Gamma cap (End(V_S)+0); m_S = least p^a with p^a 1_S in J_S.
For l in L and alpha in ZG killing V_R: alpha l in L cap V_S = B, so J_S kills H = P/B.  Computed mod p^K with
p^K Z^n in Gamma (K = v_p(|G| c), conductor of the maximal order into ZG contains |G|)."""
import ast, numpy as np, cypari2, functools, sys
pari = cypari2.Pari(); pari.allocatemem(6 * 10**9)
MATS = {}
for l in open('/home/user/e-type/research/rank84-rank96/routeA/a7_3u42_irrmats.txt'):
    k, m = l.strip().split('|', 1); MATS[int(k)] = [np.array(x, dtype=np.int64) for x in ast.literal_eval(m)]
NG = len(MATS[1])
def hnf_mod(cols, D):
    M = pari.matrix(cols.shape[0], cols.shape[1], cols.flatten().tolist())
    H = pari.mathnfmodid(M, D)
    return np.array([[int(x) for x in col] for col in H], dtype=np.int64).T
@functools.lru_cache(maxsize=None)
def gamma(order, p, K):
    """order: tuple of constituent indices (block order); returns HNF basis (n x n, columns) of Gamma_p mod p^K."""
    D = p ** K; degs = [MATS[k][0].shape[0] for k in order]; offs = np.cumsum([0] + [d * d for d in degs]); n = offs[-1]
    e = np.zeros((n, 1), dtype=np.int64)
    for k, d, o in zip(order, degs, offs): e[o:o + d * d, 0] = np.eye(d, dtype=np.int64).flatten()
    B = e
    def rmul(B, j):
        out = np.empty_like(B)
        for k, d, o in zip(order, degs, offs):
            blk = B[o:o + d * d, :].T.reshape(-1, d, d)
            out[o:o + d * d, :] = (blk @ MATS[k][j] % D).reshape(-1, d * d).T
        return out
    prev = None
    while True:
        cols = np.concatenate([B] + [rmul(B, j) for j in range(NG)], axis=1) % D
        H = hnf_mod(cols, D)
        if prev is not None and np.array_equal(H, prev): return H, offs
        prev = H; B = H
def m_exp(S, R, p, K):
    """p-adic valuation of the least scalar in J_S (S, R: sorted tuples of distinct constituent indices)."""
    order = tuple(S) + tuple(R)
    H, offs = gamma(order, p, K)
    nS = offs[len(S)]; J = H[:nS, :nS]
    one = np.zeros(nS, dtype=np.int64)
    for i, k in enumerate(S):
        d = MATS[k][0].shape[0]; one[offs[i]:offs[i] + d * d] = np.eye(d, dtype=np.int64).flatten()
    for a in range(K + 1):
        v = (one * p ** a).astype(object); ok = True
        for j in range(nS - 1, -1, -1):           # back-substitution, J upper triangular
            if v[j] % J[j, j]: ok = False; break
            q = v[j] // J[j, j]; v[:j + 1] -= q * J[:j + 1, j].astype(object)
        if ok: return a
    return K
if __name__ == '__main__':  # sanity: trivial vs sign gives 2, trivial vs the S3 2-dim gives 3
    import time; t = time.time()
    print(m_exp((1,), (2, 3, 7, 10, 15), 2, 11), m_exp((1,), (2, 3, 7, 10, 15), 3, 8), time.time() - t)
