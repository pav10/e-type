#!/usr/bin/env python3
"""Extremal theta series of an even 3-modular lattice of rank 2k (Quebbemann: theta in C[theta_A2, Delta_6],
Delta_6 = (eta(z) eta(3z))^6), in particular rank 84 (min 16), and the mod-2L counting test of Kubischta-Teixeira
(arXiv:2612.22402): vectors of norm < 2 min are pairwise incongruent mod 2L up to sign, and their norms mod 4 fix the
value of the quadratic form on L/2L.  Validation: K12 (756, 4032, 20412), rank 24 (26208).
usage: r84lit_theta.py"""
import cypari2
pari=cypari2.Pari(); pari.allocatemem(10**9)
N=40
pari("N=%d; th = sum(a=-60,60,sum(b=-60,60, if(a^2+a*b+b^2<=N, x^(a^2+a*b+b^2), 0))) + O(x^(N+1))"%N)
pari("et(m) = prod(n=1, N\\m+1, (1 - x^(m*n) + O(x^(N+1))))")
pari("D = x * (et(1)*et(3))^6")
def ext(k):   # rank 2k
    d=k//6+1
    pari("k=%d; d=%d; B = vector(d, i, th^(k-6*(i-1)) * D^(i-1)); M = matrix(d, d, i, j, polcoeff(B[j], i-1)); c = matsolve(M, vector(d, i, i==1)~); f = sum(i=1,d,c[i]*B[i])"%(k,d))
    return [int(pari("polcoeff(f,%d)"%i)) for i in range(N+1)]
print("K12:",ext(6)[:6]); print("rank 14:", ext(7)[:6]); print("rank 24:",ext(12)[:6])
c=ext(42)
for i,a in enumerate(c[:22]): print("norm",2*i,a)
n=84; m=16
even=sum(c[i]//2 for i in range(1,m) if (2*i)%4==0 and 2*i<2*m); odd=sum(c[i]//2 for i in range(1,m) if (2*i)%4==2)
print("pairs norm=0 mod 4, <32:",even, " +norm32/(2n):", c[16]/(2*n*1.0), "  bounds 2^83+-2^41-1:", 2**83+2**41-1, 2**83-2**41-1)
print("pairs norm=2 mod 4:",odd, " bounds", 2**83-2**41, 2**83+2**41)
print("ratio", (even + c[16]/(2*n))/2**83, odd/2**83)
