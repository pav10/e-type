#!/usr/bin/env python3
"""Baseline: random totally isotropic subspaces W of Gamma72/p of dimension d with no symmetry imposed.
usage: g72sub_random.py p d count outfile [seed]    (output in the candidate format of g72sub_test.py)"""
import sys, os, json, random
import numpy as np
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
G = np.array(json.load(open(os.path.join(ROOT, "results", "gamma72_structure.json")))["G"], dtype=np.int64)
p, d, cnt, fn = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
rg = np.random.default_rng(int(sys.argv[5]) if len(sys.argv) > 5 else 0)
def nullspace(A, p):
    """basis (rows) of {x : A x = 0 mod p}"""
    A = A.copy() % p; m, n = A.shape; piv = []; r = 0
    for c in range(n):
        k = next((i for i in range(r, m) if A[i, c]), None)
        if k is None: continue
        A[[r, k]] = A[[k, r]]; A[r] = (A[r] * pow(int(A[r, c]), -1, p)) % p
        for i in range(m):
            if i != r and A[i, c]: A[i] = (A[i] - A[i, c] * A[r]) % p
        piv.append(c); r += 1
        if r == m: break
    free = [c for c in range(n) if c not in piv]; out = []
    for f in free:
        x = np.zeros(n, dtype=np.int64); x[f] = 1
        for i, c in enumerate(piv): x[c] = (-A[i, f]) % p
        out.append(x)
    return np.array(out)
with open(fn, "a") as f:
    for it in range(cnt):
        W = np.zeros((0, 72), dtype=np.int64)
        while len(W) < d:
            N = nullspace((W @ G) % p, p) if len(W) else np.eye(72, dtype=np.int64)
            u = (rg.integers(0, p, len(N)) @ N) % p; v = (rg.integers(0, p, len(N)) @ N) % p
            for t in range(p):
                x = (u + t * v) % p
                if (x @ G @ x) % p == 0 and np.linalg.matrix_rank(np.vstack([W, x]).astype(float)) == len(W) + 1:
                    # rank over Q >= rank mod p is not guaranteed the other way; check mod p by nullspace size
                    W2 = np.vstack([W, x])
                    if len(nullspace((W2 @ G) % p, p)) == 72 - len(W2): W = W2; break
        assert not ((W @ G @ W.T) % p).any()
        f.write("random %d %d %s\n" % (p, d, ",".join(str(int(c)) for c in W.flatten())))
