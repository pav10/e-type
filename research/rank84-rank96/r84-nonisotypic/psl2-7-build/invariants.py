"""Stage 0 of PLAN_stage34.md: invariants of a datum and the dual test, on all Aut(K)-involution data.

For every pair (y, c) in aut_pairs.json, both orientations (y, y^-1) and both orders T1 = c(3+y) + 1+y+y^2,
T2 = (3+y)c + 1+y+y^2 (column convention; symmetric ones only):
  * Lambda_P (lambda_p.gram_lambda), rank, v_7 and v_3 of det;
  * a from the Lagrangian T(R): a = k if T(R) = (3+y)R, 0 if T(R) = (3+y^-1)R (in the orientation used);
    checked against the formula v_7(det) = t + 5k - 2a;
  * j from v_3(det) = 6 + 6j;
  * primal minimum and dual-side minimum: the dual test lattice sqrt3 (Lambda_P* cap Lambda_P/3) lies in sqrt3 L*
    (proof in README); Gram z^T B z / 3 over {z : B z = 0 mod 3}.  qfminim to norm 14 on both when LLL does not kill.
Output result_invariants.json; character (t, a, b, d, k) with b = t + k - a."""
import json, sys
import numpy as np
from lambda_p import gram_lambda, OP, pari, G
P = json.load(open(OP/'aut_pairs.json'))
I = np.eye(12, dtype=np.int64)

def v(n, p):
    n = abs(int(n)); e = 0
    while n % p == 0: n //= p; e += 1
    return e, n

def lattice(M):
    Mp = pari.matrix(M.shape[0], M.shape[1], [int(x) for x in M.flatten()])
    img = pari.qflllgram(Mp, 4)[1]; B = img.mattranspose()*Mp*img
    return pari.qflllgram(B).mattranspose()*B*pari.qflllgram(B) if False else B

def lll(B):
    R = pari.qflllgram(B); return R.mattranspose()*B*R

def dual3(B):
    n = int(pari.matsize(B)[0])
    # kernel of B mod 3 lifted: lattice {z : B z = 0 mod 3} = image of matkermod plus 3 Z^n
    K = pari.matkermod(B, 3)
    gens = pari.matconcat([pari.lift(K) if int(pari.matsize(K)[1]) else pari.matrix(n, 0), 3*pari.matid(n)])
    Z = pari.mathnf(gens)
    D = Z.mattranspose()*B*Z
    assert all(int(D[i, j]) % 3 == 0 for i in range(n) for j in range(n))
    return lll(D/3)

def minimum_le14(B):
    if min(int(B[i, i]) for i in range(int(pari.matsize(B)[0]))) < 16: return 'LLL'
    c = pari.qfminim(B, 14, 0); return int(c[0])

def lag_a(Y, T, k):
    """a from T(R), R = ker(1+Y+Y^2) on K."""
    if k == 0: return 0
    S3 = I + Y + Y@Y
    Kp = pari.matkerint(pari.matrix(12, 12, [int(x) for x in S3.flatten()]))
    nr, nc = int(pari.matsize(Kp)[0]), int(pari.matsize(Kp)[1])
    R = np.array([[int(Kp[i, j]) for j in range(nc)] for i in range(nr)], dtype=np.int64)
    TR = T@R
    def same_span(A, B):
        H1 = pari.mathnf(pari.matrix(12, A.shape[1], [int(x) for x in A.flatten()]))
        H2 = pari.mathnf(pari.matrix(12, B.shape[1], [int(x) for x in B.flatten()]))
        return H1 == H2
    if same_span(TR, (3*I+Y)@R): return k
    if same_span(TR, (3*I+np.linalg.matrix_power(Y, 2))@R): return 0
    return None

if __name__ == '__main__':
    res = []
    for idx, pp in enumerate(P):
        t, k = pp['t'], pp['k']; d = 12-t-2*k
        Yc = np.array(pp['y'], dtype=np.int64).T; Cc = np.array(pp['c'], dtype=np.int64).T
        for orient in (1, -1):
            Y = Yc if orient == 1 else Yc@Yc
            for order in (1, 2):
                T = Cc@(3*I+Y) + I + Y + Y@Y if order == 1 else (3*I+Y)@Cc + I + Y + Y@Y
                if not (G@T == (G@T).T).all() or not (Y@T@Y == T).all(): continue
                M = gram_lambda(Y, T)
                B = lattice(M); n = int(pari.matsize(B)[0]); det = pari.matdet(B)
                v7, rest = v(det, 7); v3, rest = v(rest, 3); v2, rest = v(rest, 2)
                a = lag_a(Y, T, k); j = (v3-6)/6
                ok7 = (a is not None and v7 == t+5*k-2*a)
                Bl = lll(B); Dl = dual3(B)
                mp, md = minimum_le14(Bl), minimum_le14(Dl)
                r = dict(idx=idx, orient=orient, order=order, triple=[t, d, k], rank=n, rank_ok=(n == t+7*d+8*k),
                         v2=v2, v3=v3, v7=v7, other=int(rest), a=a, v7_formula_ok=ok7, j=j,
                         char=[t, a, t+k-a, d, k] if a is not None else None,
                         primal_le14=mp, dual_le14=md, survives=(mp == 0 and md == 0))
                print(json.dumps(r), flush=True); res.append(r)
    json.dump(res, open('result_invariants.json', 'w'), indent=0)
