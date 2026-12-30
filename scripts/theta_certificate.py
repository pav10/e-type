#!/usr/bin/env python3
"""Route A, step A1 (research/rank84-rank96/PLAN_nonEtype.md): exact "theta + counts" certificates (design T).

Setting: L even, rank n, level p, det p^k, L' = sqrt(p) L^* (even, det p^(n-k)).  Target min L >= m and min L' >= m'.
theta_L, theta_L' are given by S.rows(k) of theta_targets72.Space (exact Fricke images).

Certificate statement C(J, J', LB):
  if  a_1 = .. = a_J = 0  and  b_1 = .. = b_J' = 0   (rigorous enumeration of L to norm 2J, of L' to norm 2J'),
  and a_j >= A_j, b_j >= B_j for the exhibited counts LB (lower bounds from explicit vectors),
  then a_j = 0 for all J < j < m/2 and b_j = 0 for all J' < j < m'/2.
Proof format: the LP  {all coefficients a_j, b_j >= 0 (j < T), equalities, lower bounds,
                       sum of the target coefficients >= 2}
is infeasible (coefficients are even integers, so a nonzero target sum is >= 2), certified by an exact Farkas vector
(theta_targets.lp_multi verifies it on the full system).  Coefficients j >= T are not used (sound: fewer constraints).

Usage:
  python3 scripts/theta_certificate.py validate          extremal kissing numbers (64/5, 84/3, 80/1, 72/1), known lattices
  python3 scripts/theta_certificate.py table N P K M MP  scan of (J, J', exhibited norms) for one target
"""
import sys, os, json, itertools, time
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import theta_targets as TT
tt = TT.tt; pari = tt.pari
OUT = os.path.join(HERE, "..", "results", "theta_certificate.json")

_SP = {}
SYM = False
def space(n, p, k):
    key = (n, p, k % 2)
    if key not in _SP: _SP[key] = tt.Space(p, n, k % 2, verbose=True)
    S = _SP[key]; return S, S.rows(k)

def extremal(n, p, k, m, mp):
    """unique theta series with a_1..a_{m/2-1} = b_1.. = 0 (if determined): returns (a list, b list) or None"""
    S, C = space(n, p, k); T = S.T
    idx = [0] + list(range(1, m // 2)) + [T] + [T + j for j in range(1, mp // 2)]
    E = pari.matrix(len(idx), len(C), [C[c][i] for i in idx for c in range(len(C))])
    h = pari.matrix(len(idx), 1, [1 if i in (0, T) else 0 for i in idx])[0]
    c0 = pari.matinverseimage(E, h)
    if len(c0) == 0: return None, "inconsistent"
    if len(pari.matker(E)): return None, "not unique (%d free)" % len(pari.matker(E))
    v = C * c0
    return ([tt.fr(v[i]) for i in range(T)], [tt.fr(v[T + i]) for i in range(T)]), "unique"

def certify(n, p, k, m, mp, J, Jp, LB, verbose=False, sym=False):
    """LB: dict {('a', j): bound, ('b', j): bound}.  Returns dict(status=certified|not certified|inconsistent, ...)"""
    S, C = space(n, p, k); T = S.T; d = len(C)
    eq = [0] + list(range(1, J + 1)) + [T] + [T + j for j in range(1, Jp + 1)]
    E = pari.matrix(len(eq), d, [C[c][i] for i in eq for c in range(d)])
    h = pari.matrix(len(eq), 1, [1 if i in (0, T) else 0 for i in eq])[0]
    c0 = pari.matinverseimage(E, h)
    if len(c0) == 0: return dict(status="inconsistent")
    Nk = pari.matker(E); r = len(Nk)
    targets = [j for j in range(J + 1, m // 2)] + [T + j for j in range(Jp + 1, mp // 2)]
    base = C * c0
    if r == 0:
        vals = [tt.fr(base[i]) for i in range(2 * T)]
        ok = all(vals[t] == 0 for t in targets)
        return dict(status="certified" if ok else "not certified", free=0)
    R = C * Nk
    # variables: r independent coefficient rows, targets first (all coefficient rows are >= 0)
    order = targets + [i for i in range(2 * T) if i not in eq and i not in targets]
    rws = []
    for i in order:
        cand = rws + [i]
        M = pari.matrix(len(cand), r, [R[c][q] for q in cand for c in range(r)])
        if int(pari.matrank(M)) == len(cand): rws = cand
        if len(rws) == r: break
    assert len(rws) == r
    P = pari.matrix(r, r, [R[c][q] for q in rws for c in range(r)])
    D = R * P ** (-1)
    dd = base - D * pari.matrix(r, 1, [base[q] for q in rws])[0]
    rowsD, rowsd = [], []
    def add(i, shift):
        rowsD.append([D[c][i] for c in range(r)]); rowsd.append(dd[i] - shift)
    for i in range(2 * T):
        if i in rws or i in eq: continue
        add(i, 0)
    for (side, j), bnd in LB.items():
        i = j if side == "a" else T + j
        add(i, bnd)
    if sym:                                          # L ≅ L' (modular): a_j = b_j, as two inequalities
        for j in range(1, T):
            i1, i2 = j, T + j
            if i1 in eq or i2 in eq: continue
            v1 = [D[c][i1] for c in range(r)]; v2 = [D[c][i2] for c in range(r)]
            rowsD.append([a - b for a, b in zip(v1, v2)]); rowsd.append(dd[i1] - dd[i2])
            rowsD.append([b - a for a, b in zip(v1, v2)]); rowsd.append(dd[i2] - dd[i1])
    # sum of targets >= 2
    tv = [pari(0)] * r; t0 = pari(0)
    for t in targets:
        for c in range(r): tv[c] += D[c][t]
        t0 += dd[t]
    rowsD.append(tv); rowsd.append(t0 - 2)
    m_ = len(rowsD)
    Dm = pari.matrix(m_, r, [x for row in rowsD for x in row]); dv = pari.matrix(m_, 1, rowsd)[0]
    O = pari.matrix(1, r + 1)
    st, res = TT.lp_multi(Dm, dv, O)
    return dict(status="certified" if st == "infeasible" else "not certified", free=r, targets=len(targets))

def validate():
    for (n, p, k, m, mp, kiss) in [(64, 5, 32, 18, 18, 21281280000), (84, 3, 42, 16, 16, 119421161244),
                                   (12, 3, 6, 4, 4, 756)]:
        e, why = extremal(n, p, k, m, mp)
        a = int(e[0][m // 2]) if e else None
        print(f"n={n} p={p} k={k}: extremal theta {why}; kissing {a} (expected {kiss}) {'OK' if a == kiss else 'MISMATCH'}", flush=True)
        assert a == kiss

def table(n, p, k, m, mp):
    e, why = extremal(n, p, k, m, mp)
    print(f"extremal theta: {why}", flush=True)
    A = [int(x) for x in e[0][:m // 2 + 4]]; B = [int(x) for x in e[1][:mp // 2 + 4]]
    print("  a_j (norm 2j):", {2 * j: A[j] for j in range(m // 2, m // 2 + 4)}, flush=True)
    rows = []
    for J in range(m // 2 - 1, 0, -1):
        for nx in range(0, 4):                       # exhibited counts at norms m, m+2, .., (both L and L')
            LB = {}
            for q in range(nx):
                LB[("a", m // 2 + q)] = A[m // 2 + q]; LB[("b", mp // 2 + q)] = B[mp // 2 + q]
            t0 = time.time(); r = certify(n, p, k, m, mp, J, J, LB, sym=SYM)
            rows.append(dict(J=J, enum_norm=2 * J, exhibited_norms=[m + 2 * q for q in range(nx)], **r))
            print(f"  enumerate both to norm {2*J:3d}; exhibit counts at norms {[m + 2*q for q in range(nx)]}: {r['status']} "
                  f"(free {r.get('free')}) ({time.time()-t0:.1f}s)", flush=True)
    return rows

if __name__ == "__main__":
    if sys.argv[1] == "validate": validate()
    elif sys.argv[1] == "table":
        SYM = '--modular' in sys.argv
        n, p, k, m, mp = map(int, sys.argv[2:7])
        rows = table(n, p, k, m, mp)
        res = json.load(open(OUT)) if os.path.exists(OUT) else {}
        res[f"{n}_{p}_{k}_{m}_{mp}" + ("_modular" if SYM else "")] = rows
        json.dump(res, open(OUT, "w"), indent=1)
