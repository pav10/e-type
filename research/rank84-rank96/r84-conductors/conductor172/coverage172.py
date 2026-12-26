"""Exact finite arithmetic for the conductor 172 order-three normalizer reduction."""
from itertools import combinations
from fractions import Fraction as Q

H = (1,6,36)
PRIME = 173
R = 6
S = 80
REPS = (0,1,3,7)


def det(a):
    n = len(a)
    sign = 1
    out = Q(1)
    a = [[Q(x) for x in row] for row in a]
    for i in range(n):
        h = next(j for j in range(i,n) if a[j][i])
        if h != i:
            a[i],a[h] = a[h],a[i]
            sign = -sign
        p = a[i][i]
        out *= p
        for j in range(i+1,n):
            u = a[j][i]/p
            for k in range(i,n):
                a[j][k] -= u*a[i][k]
    return sign*out


def hminus(d):
    n = 21//d
    parts = []
    for b in (0,1):
        # Multiplication by -sum a chi(a) on X^n = (-1)^(1-b).
        T = [[0]*n for _ in range(n)]
        for j in range(42):
            for a in range(pow(3,j,43),172,43):
                if not a%2: continue
                for k in range(n):
                    t,r = divmod(j+k,n)
                    T[r][k] -= a*(-1)**(b*(a//2)+(1-b)*t)
        ratio = det(T)/(344**n)
        # Remove the unwanted Euler factors at 2 (b=0) and 43 (b=1).
        parts.append(ratio/2)
    assert parts == [Q(1,2),Q(43 if d==3 else 1,4)]
    return 8*parts[0]*parts[1]


def verify():
    assert set(H)=={a for a in range(43) if pow(a,3,43)==1}
    assert len({pow(3,j,43) for j in range(42)})==42
    # 2 has order 14 in (Z/43)* and also in its quotient by H.
    assert next(j for j in range(1,43) if pow(2,j,43) in H)==14
    assert 59**2-43*9**2==-2 and 13**2-43*2**2==-3
    assert hminus(3)==43 and hminus(21)==1
    print("Relative class numbers, degrees 28 and 4:", hminus(3), hminus(21))
    assert pow(R,43,PRIME)==1 and R!=1 and (S*S+1)%PRIME==0
    A = [sum(pow(R,j*h,PRIME) for h in H)%PRIME for j in range(43)]
    D = [x-y for x,y in combinations(A,2)]
    def cost(m):
        return sum(((m*d+86)%PRIME-86)**2 for d in D)
    lb = min(cost(m)+cost(S*m) for m in range(1,PRIME))
    assert lb==3358968 and lb>42*PRIME**2
    print("Nonprincipality bound:", lb, ">",42*PRIME**2)
    orbits = [{k*pow(j,3,43)%43 for j in range(1,43)} for k in REPS]
    assert list(map(len,orbits))==[1,14,14,14]
    assert set().union(*orbits)==set(range(43))
    print("All 43 twist classes covered by exponents",REPS)


if __name__=='__main__':
    if not __debug__: raise RuntimeError("Enable assertions")
    verify()
