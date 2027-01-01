"""d = 2 exact check (isotypic 2*lambda or any 2-dim V_S): is there an integral binary B with min B >= 18, discriminant group
whose p-part (p <> 5) has exponent <= p^{v_p(m)}, no other primes, and (m coprime to 5) P^# = B + (B^#)_5 elementary with min >= 18/5?"""
from fractions import Fraction as F
import math, itertools
def vp(n, p):
    k = 0
    while n % p == 0: n //= p; k += 1
    return k
def minnorm(G, basis):
    Gr = [[sum(basis[i][k] * G[k][l] * basis[j][l] for k in range(2) for l in range(2)) for j in range(2)] for i in range(2)]
    best = None
    for x in range(-12, 13):
        for y in range(-12, 13):
            if x or y:
                v = Gr[0][0] * x * x + 2 * Gr[0][1] * x * y + Gr[1][1] * y * y
                best = v if best is None or v < best else best
    return best
def feasible(m, caps=None, verbose=False):
    caps = caps or {}
    m5 = vp(m, 5); assert m5 == 0
    sols = []
    for a in range(18, 80):
        for b in range(0, a // 2 + 1):
            for c in range(a, 4000):
                D = a * c - b * b
                if D > 25 * m * m: break
                s1 = math.gcd(a, math.gcd(b, c)); s2 = D // s1
                r = s2
                ok = True
                for p in (2, 3):
                    if vp(s2, p) > vp(m, p) or vp(s1, p) + vp(s2, p) > caps.get(p, 99): ok = False
                    while r % p == 0: r //= p
                if not ok or vp(s2, 5) > 1: continue
                while r % 5 == 0: r //= 5
                if r != 1: continue
                G = [[a, b], [b, c]]
                # B^# basis = G^{-1}; 5-part: x in B^# with 5^? x in B: elements y G^{-1} with 5 y G^{-1} integral
                Gi = [[F(c, D), F(-b, D)], [F(-b, D), F(a, D)]]
                gens = [[F(1), F(0)], [F(0), F(1)]]
                # 5-part of B^#/B: (D/5^j) * B^# mod B
                q = D // 5 ** vp(D, 5)
                extra = [[q * Gi[0][0], q * Gi[0][1]], [q * Gi[1][0], q * Gi[1][1]]]
                # lattice spanned by Z^2 and extra rows (coordinates w.r.t. B basis)
                den = 5 ** vp(D, 5)
                rows = [[den, 0], [0, den]] + [[int(e[0] * den), int(e[1] * den)] for e in extra]
                # HNF of integer rows /den
                import cypari2; pari = cypari2.Pari()
                M = pari.matrix(2, len(rows), [r[0] for r in rows] + [r[1] for r in rows])
                Hn = pari.mathnf(M)
                basis = [[F(int(Hn[i, j]), den) for i in range(2)] for j in range(2)]
                mn = minnorm(G, basis)
                if mn >= F(18, 5):
                    sols.append((G, D, (s1, s2), mn))
    return sols
if __name__ == '__main__':
    for m in (12, 24, 36, 72, 6, 8, 16):
        s = feasible(m); print(m, len(s), s[:4])
