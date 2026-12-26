"""Order-three fixed-space theta tests in the presence of a commuting 11-cycle."""
import argparse
from functools import lru_cache
from itertools import product
from math import factorial, isqrt, lcm
from pathlib import Path
import sys

parser = argparse.ArgumentParser()
parser.add_argument("certificate_directory", type=Path)
args = parser.parse_args()
certificates = args.certificate_directory.resolve()
sys.path[:0] = [str(certificates), str(certificates/"proofs")]
from base import col, mat, p
from check_theta96 import eta, prod

N = 56


@lru_cache(maxsize=None)
def theta_basis(rank):
    weight = rank//2
    first = eta(3,-1,3,N)
    # eta(9z)^3 / eta(3z) is a 3-dilation with an extra q.
    second = [0]*N
    second[1] = 1
    for i in range(3,N,3):
        for j in range(i,N):
            second[j] += second[j-i]
        if i%9==0:
            for _ in range(3):
                for j in range(N-1,i-1,-1):
                    second[j] -= second[j-i]
    return [prod([(first,weight-j),(second,j)],N) for j in range(weight+1)]


def fixed_shells(scale, copies):
    shell = [0]*N
    shell[0] = 1
    if copies == 0:
        return shell
    one = [0]*N
    bound = isqrt(2*(N-1)//scale)+1
    for x,y in product(range(-bound,bound+1), repeat=2):
        index = scale*(x*x-x*y+y*y)
        if index < N:
            one[index] += 1
    return prod([(one,copies)],N)


def admits_theta(rank, exponent, dimension, moving=False):
    weight = rank//2
    originals = theta_basis(rank)
    duals = [[v*p(3)**((exponent+weight)//2-3*i) for v in originals[weight-i]]
             for i in range(weight+1)]
    rows, moduli, targets = [], [], []
    for series,cutoff,scale in [(originals,8,11),(duals,8 if moving else 3,33)]:
        shell = fixed_shells(scale,dimension//2)
        assert not any(shell[1:cutoff])
        for index in range(N):
            expr = [v[index] for v in series]
            scale_to_int = lcm(*(int(p.denominator(coefficient)) for coefficient in expr))
            conditioned = int(index==0) if index < cutoff else shell[index]
            assert index==0 or conditioned%2==0
            rows.append([int(x*scale_to_int) for x in expr])
            moduli.append(0 if index < cutoff else 22*scale_to_int)
            targets.append(conditioned*scale_to_int)
    solution = p.matsolvemod(mat(rows),col(moduli),col(targets),int(rank==22))
    if solution == 0:
        return False
    if rank != 22:
        return True
    point, kernel = solution
    assert len(kernel)<=1
    lo,hi=None,None
    for coefficients in rows:
        offset=sum(a*b for a,b in zip(coefficients,point))
        slope=sum(a*b for a,b in zip(coefficients,kernel[0])) if len(kernel) else 0
        if slope>0:
            bound=int(p.ceil(-offset/slope))
            lo=bound if lo is None else max(lo,bound)
        elif slope<0:
            bound=int(p.floor(-offset/slope))
            hi=bound if hi is None else min(hi,bound)
        elif offset<0:
            return False
    return lo is None or hi is None or lo<=hi


def main():
    for rank, dimension, moving in [(22,2,False),(42,2,False),(40,0,True),(44,4,True)]:
        gamma_power = (p(200000)/314159)**rank * factorial(rank//2+1)**2
        dual_minimum = 16 if moving else 6
        values = [
            t for t in range(dimension//2,2*rank+1,10)
            if t%2==(rank//2)%2 and 16**rank <= gamma_power * 3**t
            and dual_minimum**rank <= gamma_power * 3**(2*rank-t)
            and admits_theta(rank,t,dimension,moving)
        ]
        print("rank",rank,"11-fixed dimension",dimension,"also moving",moving,
              "allowed 3-exponents",values,flush=True)


if __name__ == "__main__":
    main()
