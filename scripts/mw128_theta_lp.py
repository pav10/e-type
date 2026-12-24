#!/usr/bin/env python3
"""MW128: theta-series linear programme for the pair (L, L*) and the two companion lattices N = L* cap (1/2)L and
N* = L + 2L* (PLAN 8.20).  theta_L = sum_a c_a F^a E^(k-a) in M_2k(Gamma_0(4)), k = rank/4, with
F = theta_3(q)^4 = sum r_4(n) q^n and E = theta_2(q)^4/16 = sum_{n odd} sigma(n) q^n.  The three cusps give
  theta_L*(4 tau) = det^(1/2) 4^-k sum c_a F^a (F/16 - E)^(k-a)                       (norm v <-> q^(2v))
  A(tau)          = sum c_a (16E)^a (F/16)^(k-a) = eps * 2^(-r/2) * sum_{x in N*} (-1)^(|x|^2/2) q^(|x|^2/2)
  theta_N(tau)    = eps * 2^(r/2) * det(N*)^(1/2) 2^(-2k)... (see code)                 (u = q^(1/4), norm v <-> u^(2v))
where 2^r = [L* : N] and eps = +-1 is the sign of the Gauss sum of (-1)^(2|x|^2) on L*/N.
Mode 'toy': validates all formulas on L = D4(2)^2 by brute-force enumeration.
Mode 'mw' : exact solution of the linear equalities for MW128 and an LP on what remains."""
import sys, itertools, json, os
from fractions import Fraction as Fr
T = 40                                              # truncation order (in q, resp. u)
def mul(a, b, n=None):
    n = n or T; c = [0] * n
    for i, x in enumerate(a[:n]):
        if x:
            for j, y in enumerate(b[:n - i]):
                if y: c[i + j] += x * y
    return c
def pw(a, e, n=None):
    n = n or T; r = [0] * n; r[0] = 1
    for _ in range(e): r = mul(r, a, n)
    return r
def solve(M, b):
    """exact Gauss-Jordan: returns (particular solution, nullspace basis, consistent?) for M x = b over Q"""
    m = [[Fr(x) for x in row] + [Fr(y)] for row, y in zip(M, b)]; nc = len(M[0]); piv = []; r = 0
    for c in range(nc):
        p = next((i for i in range(r, len(m)) if m[i][c] != 0), None)
        if p is None: continue
        m[r], m[p] = m[p], m[r]; pv = m[r][c]; m[r] = [x / pv for x in m[r]]
        for i in range(len(m)):
            if i != r and m[i][c] != 0: f = m[i][c]; m[i] = [x - f * y for x, y in zip(m[i], m[r])]
        piv.append(c); r += 1
        if r == len(m): break
    ok = all(row[-1] == 0 for row in m[r:])
    x0 = [Fr(0)] * nc
    for i, c in enumerate(piv): x0[c] = m[i][-1]
    free = [c for c in range(nc) if c not in piv]; ns = []
    for f in free:
        v = [Fr(0)] * nc; v[f] = Fr(1)
        for i, c in enumerate(piv): v[c] = -m[i][f]
        ns.append(v)
    return x0, ns, ok
def theta3(n):
    s = [0] * n; i = 0
    while i * i < n: s[i * i] += 1 if i == 0 else 2; i += 1
    return s
def FE(n):
    F = pw(theta3(n), 4, n)
    E = [0] * n
    for m in range(1, n, 2): E[m] = sum(d for d in range(1, m + 1) if m % d == 0)
    return F, E
def forms(k, n):
    """rows a = 0..k of the four linear maps c -> series (lists of Fractions), without eps"""
    F, E = FE(n); F = [Fr(x) for x in F]; E = [Fr(x) for x in E]
    F16mE = [f / 16 - e for f, e in zip(F, E)]; F16 = [f / 16 for f in F]; E16 = [16 * e for e in E]
    G = [f - 16 * e for f, e in zip(F, E)]                                      # theta_4^4
    PF = [pw(F, a, n) for a in range(k + 1)]
    def fam(X, Y): PX = [pw(X, a, n) for a in range(k + 1)]; PY = [pw(Y, a, n) for a in range(k + 1)]; return [mul(PX[a], PY[k - a], n) for a in range(k + 1)]
    return {"L": fam(F, E), "Ld": fam(F, F16mE), "A": fam(E16, F16), "Nu": [[(-1) ** a * x for x in row] for a, row in enumerate(fam(G, E))]}
def toy():
    # L = D4(2) + D4(2): vectors sqrt2 * D4 ; brute force
    import math
    k = 2; n = 24
    def d4(R):   # D4 vectors of norm <= R (integer coordinates, even sum)
        r = int(math.isqrt(R)) + 1
        return [v for v in itertools.product(range(-r, r + 1), repeat=4) if sum(v) % 2 == 0 and sum(x * x for x in v) <= R]
    def d4s(R):  # D4* = Z^4 union (Z+1/2)^4, coordinates doubled
        r = int(math.isqrt(4 * R)) + 1
        return [v for v in itertools.product(range(-r, r + 1), repeat=4) if len({x % 2 for x in v}) == 1 and sum(x * x for x in v) <= 4 * R]
    # theta of D4(2): norm 2|v|^2 -> q^(|v|^2); D4(2)* = D4*(1/2): norm |w|^2/2, w in D4*
    def ser(vals, n):
        s = [0] * n
        for v in vals:
            if v < n: s[v] += 1
        return s
    tD = ser([sum(x * x for x in v) for v in d4(n)], n)                     # theta_{D4(2)}: q^(norm/2) = q^{|v|^2}
    tL = mul(tD, tD, n)
    fm = forms(k, n)
    # solve c from theta_L
    c, ns, ok = solve([[fm["L"][a][i] for a in range(k + 1)] for i in range(6)], tL[:6]); assert ok and not ns; print("toy c =", c)
    comb = lambda key, m: [sum(c[a] * fm[key][a][i] for a in range(k + 1)) for i in range(m)]
    assert comb("L", n) == tL
    # L*: norm |w|^2/2 with w in D4* (doubled coords: |w|^2 = s/4): norm = s/8 ; theta_L*(4 tau): q^(2 norm) = q^(s/4)
    tDs = ser([sum(x * x for x in v) // 4 for v in d4s(n) if sum(x * x for x in v) % 4 == 0], n)    # all s are = 0 mod 4
    tLs = mul(tDs, tDs, n); det = 2 ** 12
    pred = [Fr(2 ** 6, 4 ** k) * x for x in comb("Ld", n)]
    print("toy L* check:", pred[:12] == [Fr(x) for x in tLs[:12]], tLs[:8])
    # N = L* cap L/2 : per component D4*(1/2) cap D4(1/2) -> w in D4 (norm |w|^2/2) ; N* = L + 2L* : sqrt2 * D4*
    tN = ser([sum(x * x for x in v) for v in d4(n)], n)       # u^(2 norm) = u^{|w|^2}
    tN2 = mul(tN, tN, n)
    tNs = ser([sum(x * x for x in v) // 4 for v in d4s(n) if True], n)   # N*: norm 2|w|^2 = s/2, q^(norm/2) = q^(s/4)
    tNs2 = mul(tNs, tNs, n)
    A = comb("A", n); r = 4                                   # [L*:N] = [D4* : D4]^2 = 16 = 2^4
    for eps in (1, -1):
        okA = [eps * Fr(2 ** (r // 2)) * x for x in A[:12]] == [Fr((-1) ** i * x) for i, x in enumerate(tNs2[:12])]
        # theta_N = eps * 2^(r/2) * det(N*)^(1/2) * 2^(-4k) * sum c_a (-1)^a G(u)^a (16E(u))^(k-a) / 16^(k-a) ...
        detNs = Fr(det, 2 ** (2 * r))
        const = eps * Fr(2 ** (r // 2)) * Fr(int(detNs ** Fr(1, 2)) if False else 1)
        Nu = comb("Nu", n)
        ratio = {Fr(t, 1) / x for t, x in zip(tN2[:12], Nu[:12]) if x != 0}
        print("eps", eps, "A check:", okA, " theta_N proportional:", len(ratio) == 1 and all((x == 0) == (t == 0) for t, x in zip(tN2[:12], Nu[:12])), ratio)
if __name__ == "__main__" and sys.argv[1] == "toy": toy()

def mw(eps, hyp_dual=6, T_=48, extra=()):
    """hyp_dual: assume L* has no vectors of norm <= hyp_dual/2 (m = 1..hyp_dual in q^(2 norm))"""
    k = 32; n = T_; fm = forms(k, n)
    kd = Fr(2 ** 60, 4 ** k)
    rows, rhs, names = [], [], []
    def eq(key, i, val, scale=1): rows.append([scale * fm[key][a][i] for a in range(k + 1)]); rhs.append(Fr(val)); names.append((key, i))
    eq("L", 0, 1)
    for i in range(1, 11): eq("L", i, 0)
    if eps: rows.append([Fr(1)] + [Fr(0)] * k); rhs.append(Fr(eps * 2 ** 116)); names.append(("c0", 0))
    eq("Ld", 0, 1, kd)
    for i in range(1, hyp_dual + 1): eq("Ld", i, 0)
    for (key, i, val) in extra: eq(key, i, val, kd if key == "Ld" else 1)
    x0, ns, ok = solve(rows, rhs)
    return fm, x0, ns, ok, kd
def series(fm, key, c, n, scale=1): return [scale * sum(c[a] * fm[key][a][i] for a in range(len(c))) for i in range(n)]
if __name__ == "__main__" and sys.argv[1] == "mw":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from _exact_lp import lp_max
    hyp = int(sys.argv[2]) if len(sys.argv) > 2 else 6; n = int(sys.argv[3]) if len(sys.argv) > 3 else 60
    use_c0 = (len(sys.argv) <= 4 or sys.argv[4] != "noc0")
    out = {}
    for eps in ((1, -1) if use_c0 else (0,)):
        fm, x0, ns, ok, kd = mw(eps, hyp, n)
        print("eps = %+d: equalities consistent: %s, free parameters: %d" % (eps, ok, len(ns)), flush=True)
        if not ok: continue
        base = {key: series(fm, key, x0, n, kd if key == "Ld" else 1) for key in ("L", "Ld")}
        dirs = [{key: series(fm, key, v, n, kd if key == "Ld" else 1) for key in ("L", "Ld")} for v in ns]
        d = len(ns)
        R = [(key, i) for key in ("L", "Ld") for i in range(n) if any(dd[key][i] != 0 for dd in dirs) or base[key][i] != 0]
        A = [[dd[key][i] for dd in dirs] for key, i in R]; b0 = [base[key][i] for key, i in R]
        res = {}
        st, _, y = lp_max([0] * d, A, b0); print("   feasibility (exact):", st, flush=True); res["feasible"] = st
        if st == "optimal":
            for key, i, label in [("L", 11, "a(norm 22)")] + [("Ld", m, "b(norm %.1f)" % (m / 2)) for m in range(hyp + 1, 13)]:
                r = R.index((key, i))
                hi = lp_max(A[r], A, b0); lo = lp_max([-x for x in A[r]], A, b0)
                vhi = None if hi[0] != "optimal" else float(hi[1] + b0[r]); vlo = None if lo[0] != "optimal" else float(-lo[1] + b0[r])
                res[label] = [lo[0], vlo, hi[0], vhi]; print("   %-14s min %s (%s)  max %s (%s)" % (label, vlo, lo[0], vhi, hi[0]), flush=True)
        out[str(eps)] = res
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "mw128_theta_lp_%d%s.json" % (hyp, "" if use_c0 else "_noc0")), "w"), indent=1)
