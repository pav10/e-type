"""Exact rational LP (dense simplex with Bland's rule, Fractions).  maximize c.y subject to A y >= -b (y free)."""
from fractions import Fraction as Fr
def lp_max(c, A, b):
    """maximize c.y  s.t.  A y + b >= 0, y free.  Returns ('infeasible'|'unbounded'|'optimal', value, y)."""
    m, d = len(A), len(c)
    # y = p - q (p, q >= 0); slack s = A y + b >= 0.  Variables: p (d), q (d), s (m), artificials t (m).
    # rows: A p - A q - s + sign*t = -b  -> make rhs >= 0
    n = 2 * d + m
    T = []; basis = []
    for i in range(m):
        row = [Fr(x) for x in A[i]] + [-Fr(x) for x in A[i]] + [Fr(0)] * m; row[2 * d + i] = Fr(-1); rhs = -Fr(b[i])
        if rhs < 0: row = [-x for x in row]; rhs = -rhs
        T.append(row + [Fr(0)] * m + [rhs]); T[i][n + i] = Fr(1); basis.append(n + i)
    def pivot(r, col):
        pv = T[r][col]; T[r] = [x / pv for x in T[r]]
        for i in range(len(T)):
            if i != r and T[i][col] != 0:
                f = T[i][col]; T[i] = [x - f * y for x, y in zip(T[i], T[r])]
        basis[r] = col
    def simplex(obj, ncols):
        # obj: list of costs (maximize); reduced costs computed on the fly
        while True:
            z = [obj[j] - sum(obj[basis[i]] * T[i][j] for i in range(m)) for j in range(ncols)]
            col = next((j for j in range(ncols) if z[j] > 0 and j not in basis), None)
            if col is None: return "optimal"
            best = None
            for i in range(m):
                if T[i][col] > 0:
                    ratio = T[i][-1] / T[i][col]
                    if best is None or ratio < best[0] or (ratio == best[0] and basis[i] < basis[best[1]]): best = (ratio, i)
            if best is None: return "unbounded"
            pivot(best[1], col)
    obj1 = [Fr(0)] * n + [Fr(-1)] * m
    simplex(obj1, n + m)
    if sum(T[i][-1] for i in range(m) if basis[i] >= n) != 0: return "infeasible", None, None
    for i in range(m):                                   # drive artificials out
        if basis[i] >= n:
            col = next((j for j in range(n) if T[i][j] != 0), None)
            if col is not None: pivot(i, col)
    obj2 = [Fr(x) for x in c] + [-Fr(x) for x in c] + [Fr(0)] * m + [Fr(-10 ** 9)] * m
    for i in range(m):
        if basis[i] >= n: obj2[basis[i]] = Fr(0)
    st = simplex(obj2, n)
    if st == "unbounded": return st, None, None
    x = [Fr(0)] * (n + m)
    for i in range(m): x[basis[i]] = T[i][-1]
    y = [x[j] - x[d + j] for j in range(d)]
    return "optimal", sum(Fr(ci) * yi for ci, yi in zip(c, y)), y
if __name__ == "__main__":
    print(lp_max([1, 1], [[-1, 0], [0, -1], [1, 0], [0, 1]], [3, 2, 0, 0]))     # max x+y, x<=3, y<=2 -> 5
    print(lp_max([1], [[1], [-1]], [-2, 1]))                                     # x>=2, x<=1 -> infeasible
