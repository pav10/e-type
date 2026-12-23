#!/usr/bin/env python3
"""MW128, class c*t points with finite (simple) poles: as mw128_ct_support.py, but g = p(t) + tail, tail = sum_{i<=-2} g_i t^i (residues 1/c, even number of poles => g_{-1} = 0).  Arg: K = tail length.
Mechanical support analysis of the Artin-Schreier conditions on F = x^3 + t^65 + a6.
R(F)_m = sum_k F_{m 2^k}^(1/2^k) for odd m, and Tr F_0 = 0.  [x^3]_n = sum_{a + 2b = n} x_a x_b^2, where
x_1 = c, x_{2i} = g_i^2, and the other x_n = 0.  A variable g_i is forced to 0 when some equation has exactly one
term that is not yet known to vanish, and that term is c^? g_i^? (or c^? g_16^? g_i^?).  Prints the surviving
variables and equations."""
deg = 16; K = int(__import__("sys").argv[1]) if len(__import__("sys").argv) > 1 else 0
def xs(n):                     # variables in x_n: 'c' or ('g', i); None if x_n = 0
    if n == 1: return 'c'
    if n % 2 == 0 and -K <= n // 2 <= deg and n // 2 != -1: return n // 2
    return None
def terms(n):                  # monomials of F_n: list of tuples of variable names (with repetition)
    T = []
    for b in range(-2 * K, 2 * deg + 1):
        a = n - 2 * b
        A, B = xs(a), xs(b)
        if A is not None and B is not None: T.append((A, B))
    if n == 65: T.append(('one',))
    if n == 0: T.append(('a6',))
    return T
zero = set()
eqs = {}
for m in range(1, 97, 2):
    E = []
    k = 0
    while m * 2 ** k <= 96:
        E += [(m * 2 ** k, tm) for tm in terms(m * 2 ** k)]; k += 1
    eqs[m] = E
def alive(tm):
    return all(v not in zero for v in tm if isinstance(v, int))
changed = True
while changed:
    changed = False
    for m, E in eqs.items():
        L = [tm for (_, tm) in E if alive(tm)]
        if len(L) == 1:
            vs = set(v for v in L[0] if isinstance(v, int) and v != deg)
            if len(vs) == 1:
                v = vs.pop(); zero.add(v); changed = True; print("m = %d forces g_%d = 0  (term %s)" % (m, v, L[0]))
            elif len(vs) == 0 and L[0] not in [('c', deg), (deg, 'c')]:
                print("m = %d: lone term %s (constant/c/g16 only)" % (m, L[0]))
free = [i for i in range(-K, deg + 1) if i not in zero]
print("free variables: g_i, i in", free, " (+ c)")
for m, E in sorted(eqs.items()):
    L = [(n, tm) for (n, tm) in E if alive(tm)]
    if L: print("E_%d:" % m, L)
