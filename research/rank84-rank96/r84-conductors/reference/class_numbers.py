"""Relative class numbers for conductors 129 and 172 and their C3 fixed fields."""

from fractions import Fraction
from math import gcd

from verify import det, relative


CYCLOTOMIC = {
    3: [1, 1, 1],
    7: [1] * 7,
    21: [1, -1, 0, 1, -1, 0, 1, 0, -1, 1, 0, -1, 1],
}
LOG43 = {pow(3, i, 43): i for i in range(42)}


def primitive_product(small_conductor, order):
    """Product of the -B_1/2 factors with nontrivial 43-part of exact order."""
    modulus = 43 * small_conductor
    polynomial = CYCLOTOMIC[order]
    degree = len(polynomial) - 1
    coefficients = [0] * order
    for value in range(1, modulus):
        if gcd(value, modulus) != 1:
            continue
        sign = 1 if value % small_conductor == 1 else -1
        coefficients[LOG43[value % 43] % order] -= sign * value

    columns = []
    for shift in range(degree):
        column = [0] * shift + coefficients
        for index in range(len(column) - 1, degree - 1, -1):
            lead = column[index]
            for j in range(degree):
                column[index - degree + j] -= lead * polynomial[j]
        columns.append(column[:degree])
    multiplication = [list(row) for row in zip(*columns)]
    return Fraction(det(multiplication), (2 * modulus) ** degree)


def signature_rank(small):
    """Signatures of norms of cyclotomic units to the real degree-14 field."""
    m = 43 * small
    order_three = {pow(3, 14 * i, 43) for i in range(3)}
    subgroup = [a for a in range(1, m) if a % small == 1 and a % 43 in order_three]
    seen = set()
    embeddings = []
    for a in range(1, m):
        if gcd(a, m) == 1 and a not in seen:
            embeddings.append(a)
            seen.update((a * h * sign) % m for h in subgroup for sign in (-1, 1))
    assert len(embeddings) == 14
    rows = [(1 << 14) - 1]
    for divisor in (m, 43):
        for b in range(1, divisor):
            if gcd(b, divisor) != 1:
                continue
            odd = b if b % 2 else b + divisor
            signs = [
                sum(((a * h) % divisor) * odd // divisor for h in subgroup) % 2
                for a in embeddings
            ]
            rows.append(sum(bit << i for i, bit in enumerate(signs)))
    rank = 0
    for bit in range(14):
        pivot = next((row for row in rows if row >> bit & 1), 0)
        if pivot:
            rank += 1
            rows = [row ^ pivot if row >> bit & 1 else row for row in rows]
    return rank


if __name__ == "__main__":
    assert len(LOG43) == 42
    for small, expect in ((3, (37821539, 203)), (4, (792653572, 43))):
        f3, f7, f21 = (primitive_product(small, order) for order in (3, 7, 21))
        full = relative(1) * f3 * f7 * f21
        fixed = relative(3) * f7
        assert (full, fixed) == expect and full % 3 and fixed % 3
        rank = signature_rank(small)
        assert rank == 13
        determinant_choices = 1 if small == 3 else 2
        ramified_choices = 3 if small == 3 else 1
        models = ramified_choices * determinant_choices * fixed * 2 ** (14 - rank)
        print(43 * small, "character products", f3, f7, f21,
              "relative class numbers", full, fixed, "signature rank", rank,
              "upper bound on models", models)
