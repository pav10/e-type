"""Even 3-elementary lattices of rank 16 and determinant 3^4: theta in M_8(Gamma0(3)) = <a^8, a^5 c^3, a^2 c^6>,
a = theta_A2, b^3 = eta(z)^9/eta(3z)^3, c^3 = a^3 - b^3; Fricke swaps b and c.  Shows N1 = 48 + 9 M1, where
N1 = #norm-2 vectors of Y and M1 = #norm-2 vectors of sqrt(3) Y^#; checked on E6+E6+A2+A2."""
from fractions import Fraction as F
N=10
def mul(x,y):
    z=[0]*N
    for i,p in enumerate(x):
        for j,q in enumerate(y):
            if i+j<N: z[i+j]+=p*q
    return z
def pw(x,n):
    r=[1]+[0]*(N-1)
    for _ in range(n): r=mul(r,x)
    return r
a=[0]*N
for x in range(-6,7):
    for y in range(-6,7):
        if x*x+x*y+y*y<N: a[x*x+x*y+y*y]+=1
def eta_q(k,s):   # prod_n (1-q^(s n))^k as a power series (k may be negative)
    r=[1]+[0]*(N-1)
    for n in range(1,N):
        if s*n>=N: break
        f=[1]+[0]*(N-1)
        if k>0: f[s*n]=-1; r=mul(r,pw(f,k))
        else:
            g=[1 if i%(s*n)==0 else 0 for i in range(N)]; r=mul(r,pw(g,-k))
    return r
b3=mul(eta_q(9,1),eta_q(-3,3)); c3=[x-y for x,y in zip(pw(a,3),b3)]
B=[pw(a,8),mul(pw(a,5),c3),mul(pw(a,2),pw(c3,2))]; W=[pw(a,8),mul(pw(a,5),b3),mul(pw(a,2),pw(b3,2))]
# theta_Y = B0 + x1 B1 + x2 B2;  theta_{sqrt3 Y#} = (81/3^8 * 3^2) (W0 + x1 W1 + x2 W2) = (1/9)(...)
# constant of the dual = 1  =>  1 + x1 + x2 = 9
for x1 in (F(-16,9), F(0), F(4)):
    x2=8-x1
    th=[B[0][i]+x1*B[1][i]+x2*B[2][i] for i in range(N)]
    du=[F(W[0][i]+x1*W[1][i]+x2*W[2][i],9) for i in range(N)]
    print('x1=%s  N1=%s  M1=%s  N1-9M1=%s'%(x1,th[1],du[1],th[1]-9*du[1]))
# E6+E6+A2+A2: N1 = 72+72+6+6 = 156, M1 = 6+6 (A2^# minimal vectors, norm 2/3); 48+9*12 = 156
print('E6^2 A2^2 check:', 48+9*12==156)
