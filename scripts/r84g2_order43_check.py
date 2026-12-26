#!/usr/bin/env python3
"""r84g2: exact arithmetic used in results/r84g2_order43.md (Theorem A).  Standard library only."""
from fractions import Fraction
from math import factorial


def order_mod(a, n):
    k, x = 1, a % n
    while x != 1:
        x = x * a % n
        k += 1
    return k


def factor(n):
    f, p = [], 2
    while p * p <= n:
        while n % p == 0:
            f.append(p)
            n //= p
        p += 1
    if n > 1:
        f.append(n)
    return f


def cyclo(k, x):
    # Phi_k(x) by exact division
    num = x ** k - 1
    for d in range(1, k):
        if k % d == 0:
            num //= cyclo(d, x)
    return num


# residue degrees in Q(zeta_43)
for p, f in [(2, 14), (3, 42), (7, 6), (11, 7)]:
    assert order_mod(p, 43) == f, (p, order_mod(p, 43))
print("residue degrees in Q(zeta_43): 2 -> 14, 3 -> 42 (inert), 7 -> 6, 11 -> 7")

# Blichfeldt: gamma_42^42 <= (2/pi)^42 * Gamma(23)^2 = (2/pi)^42 (22!)^2, with pi > 3.14159.
# An involution commuting with sigma would give a rank-42 lattice of minimum >= 16 and determinant <= 2^42,
# i.e. 16^42 <= gamma_42^42 2^42, i.e. gamma_42^42 >= 8^42.
bound = Fraction(2 * 100000, 314159) ** 42 * factorial(22) ** 2
assert bound < 8 ** 42
print("gamma_42^42 <= %.4g < 8^42 = %.4g" % (float(bound), 8.0 ** 42))

# Minkowski bound for the 3-part of a finite subgroup of GL_n(Q): sum floor(n / (2 * 3^k)), k >= 0
def mink3(n):
    s, q = 0, 2
    while q <= n:
        s += n // q
        q *= 3
    return s
assert mink3(42) == 30 and mink3(42) < 43
print("Minkowski: 3-part of a finite subgroup of GL_42(Q) divides 3^%d" % mink3(42))

# dimensions used: phi(129) = phi(172) = 84, phi(301) = 252, phi(43*9) = 252
assert (2 * 42, 2 * 42, 6 * 42) == (84, 84, 252)

# Lemma S (simple groups): cyclotomic values
assert cyclo(3, 43) == 3 * 631 and cyclo(4, 43) == 2 * 5 ** 2 * 37 and cyclo(6, 43) == 13 * 139
assert 43 ** 2 - 1 == 2 ** 3 * 3 * 7 * 11
assert 2 ** 14 - 1 == 3 * 43 * 127
assert 3 ** 7 - 1 == 2 * 1093
assert 11 ** 2 - 1 == 2 ** 3 * 3 * 5
assert order_mod(7, 43) == 6 and 7 ** 6 - 1 == 2 ** 4 * 3 ** 2 * 19 * 43
for p in [2, 3, 7, 11]:
    assert 43 not in factor(p ** 2 - 1)
print("Lemma S arithmetic: Phi_3(43)=3*631, Phi_4(43)=2*5^2*37, Phi_6(43)=13*139, 2^14-1=3*43*127, "
      "3^7-1=2*1093, 11^2-1=120")

# Glauberman step: no power of 2 in [2, 42] is congruent to +-1 mod 43
assert all((2 ** k) % 43 not in (1, 42) for k in range(1, 6))
print("2^k mod 43 for 2^k <= 42:", [(2 ** k) % 43 for k in range(1, 6)])
print("all checks passed")
