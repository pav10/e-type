"""Exact coefficient check for the denominator-three cusp obstruction."""
from fractions import Fraction as Q
from math import comb, factorial
N = 8


def determinant_bounds():
    expected = {40: [40], 44: [42, 52]}
    for rank, residue in [(40, 0), (44, 2)]:
        hermite_power = Q(200000, 314159)**rank * factorial(rank//2+1)**2
        allowed = [
            t for t in range(residue, 2*rank+1, 10)
            if 16**rank <= hermite_power * 3**min(t, 2*rank-t)
        ]
        assert allowed == expected[rank]
        print("Rank", rank, "allowed determinant exponents", allowed)
    assert [t for t in expected[44] if 40+t-42 <= 2*20] == [42]
    print("Full gluing index:", 3**20)


def multiply(a, b):
    return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(N)]


def power(a, n):
    v = [1] + [0]*(N-1)
    for _ in range(n):
        v = multiply(v, a)
    return v


def eta_product(exponents, shift):
    v = [0]*N
    v[shift] = 1
    for d, r in exponents:
        for k in range(d, N, d):
            for _ in range(abs(r)):
                if r > 0:
                    for j in range(N-1, k-1, -1):
                        v[j] -= v[j-k]
                else:
                    for j in range(k, N):
                        v[j] += v[j-k]
    return v


def basis(a, b, k, step):
    return [multiply(power(a, k-step*i), power(b, i))
            for i in range(k//step+1)]


def cancel(forms):
    # Choose the first coefficients so the series starts with 1 + O(q^n).
    z = [1] + [0]*(N-1)
    coeffs = []
    for i, f in enumerate(forms):
        assert f[:i+1] == [0]*i + [1]
        coeffs.append(z[i])
        z = [x-coeffs[-1]*y for x,y in zip(z,f)]
    return coeffs


def cmul(x, y):
    # Pairs encode a+b omega with omega^2+omega+1=0.
    a,b = x
    c,d = y
    return a*c-b*d, a*d+b*c-b*d


def cpow(x, n):
    v = (1,0)
    for _ in range(n):
        v = cmul(v,x)
    return v


def cusp_monomial(forms, i):
    # A maps to omega^2 A, B to B + (2+omega) A/9, through q^3.
    ret = [[0,0] for j in range(4)]
    for j in range(min(3,i)+1):
        k = cmul(cpow((-1,-1),20-i), cpow((Q(2,9),Q(1,9)),i-j))
        for n in range(4):
            for b in (0,1):
                ret[n][b] += comb(i,j)*k[b]*forms[j][n]
    return ret


def identity():
    A = eta_product([(1,3),(3,-1)],0)
    B = eta_product([(9,3),(3,-1)],1)
    assert A[:4] == [1,-3,0,6] and B[:4] == [0,1,0,0]
    forms = basis(A,B,20,1)
    coeffs = cancel(forms[:8])
    values = []
    for i in range(11):
        c = cusp_monomial(forms,i)
        if i < 10:
            d = cusp_monomial(forms,20-i)
            c = [[x+3**(30-3*i)*y for x,y in zip(s,t)]
                 for s,t in zip(c,d)]
        assert c[0][1] == 0 and c[3][1] == 0
        values.append(c[3][0]-120*c[0][0]-108*c[1][0]-18*c[2][1])
    assert values[8:] == [0,0,0]
    result = sum(x*y for x,y in zip(coeffs,values))
    assert result == -Q(12040,27)
    print("Ordinary coefficients", coeffs)
    print("Cusp functional", " ".join(map(str,values)))
    print("Forced value", result)
    return -result


def shell_bound():
    A2 = [0]*N
    # x^2-xy+y^2 >= (x^2+y^2)/2.
    for x in range(-4,5):
        for y in range(-4,5):
            k = x*x-x*y+y*y
            if k < N:
                A2[k] += 1
    delta = eta_product([(1,6),(3,6)],1)
    forms = basis(A2,delta,20,6)
    coeffs = cancel(forms)
    assert sum(x*y[4] for x,y in zip(coeffs,forms)) == 360360
    assert forms[3][3:5] == [1,-6]
    print("Rank-40 level-three shell bound", 360360//6)
    return 360360//6


if __name__ == "__main__":
    assert __debug__
    determinant_bounds()
    forced = identity()
    upper = shell_bound()
    assert forced > 120
    assert 3**5*forced-120 == 108240 > upper
    print("Both local types excluded")
