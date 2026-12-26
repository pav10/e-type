"""Congruence checks for commuting prime-order elements and involutions."""
import argparse
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction
from math import ceil, floor
from itertools import product
from math import isqrt, lcm
from pathlib import Path
import sys

parser = argparse.ArgumentParser()
parser.add_argument("certificate_directory", type=Path)
options = parser.parse_args()
sys.path.insert(0, str(options.certificate_directory.resolve()))
from verify_two84 import col, eta_lists, extra, limits, mat, p, tr

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


@lru_cache(maxsize=None)
def theta_system(rank, parity, coset):
    start = list(eta_lists(rank, parity, 2 if coset else 0, rank + 4))
    degree = len(start)
    constraints = [(h, j) for h in range(4) for j in range(8)]
    if not coset:
        constraints.extend((h, j) for h in (2, 3) for j in range(9, 30, 2))
    columns = [col([form[h][j] for form in start]) for h, j in constraints]
    if coset:
        columns.extend(col(row) for row in extra(rank, parity))
    initial = p.Mat(columns)
    pivots = [int(i)-1 for i in p.matindexrank(initial)[1]]
    indices = [(h, j) for h in range(4) for j in range(8, rank+4)]
    coeff = [col([form[h][j] for form in start]) for h, j in indices]
    # Complete to a basis using coefficients of the original theta series.
    extended = p.Mat([columns[i] for i in pivots] + coeff[:degree-8])
    free = [int(i)-1 for i in p.matindexrank(extended)[1] if int(i)>len(pivots)]
    assert len(free) + len(pivots) == degree
    basis = p.Mat([extended[i] for i in list(range(len(pivots))) + free])
    inverse = basis**-1
    redundant = [i for i in range(len(columns)) if i not in pivots]
    return pivots, redundant, initial.ncols(), inverse*p.Mat([columns[i] for i in redundant]), indices, inverse*p.Mat(coeff)


def congruences(base, linear, observations, positivity=()):
    """Enforce each cyclic orbit congruence with integer theta parameters."""
    rows, moduli, targets = [], [], []
    for index, modulus, target in observations:
        terms = linear[index]
        const = target-base[index]
        den = lcm(int(p.denominator(const)), int(p.denominator(terms)))
        row = [int(term*den) for term in terms]
        mod = modulus*den
        rhs = int(const*den)
        if not any(row):
            if (rhs % mod if mod else rhs) != 0:
                return False
            continue
        rows.append(row)
        moduli.append(mod)
        targets.append(rhs)
    if not rows:
        return True
    solution = p.matsolvemod(mat(rows), col(moduli), col(targets), int(bool(positivity)))
    if solution == 0:
        return False
    if positivity:
        point, basis = solution
        inequalities = []
        for index in positivity:
            const,terms=base[index],linear[index]
            rhs = const + sum(a*b for a,b in zip(terms,point))
            row = [sum(a*b for a,b in zip(terms,c)) for c in basis]
            if any(row):
                inequalities.append([Fraction(str(r)) for r in [rhs,*row]])
            elif rhs < 0:
                return False
        return positive_integer_point(inequalities)
    return True


def positive_integer_point(inequalities):
    """Check affine nonnegativity in two integer parameters when bounded."""
    if not inequalities or len(inequalities[0]) != 3:
        return True
    lower = [(-b/c,-a/c) for a,b,c in inequalities if c>0]
    upper = [(-b/c,-a/c) for a,b,c in inequalities if c<0]
    x_inequalities = [(b,a) for a,b,c in inequalities if not c]
    x_inequalities.extend((u-l,v-m) for l,m in lower for u,v in upper)
    lo, hi = None, None
    for coefficient, constant in x_inequalities:
        if coefficient>0:
            bound=ceil(-constant/coefficient)
            lo=bound if lo is None else max(lo,bound)
        elif coefficient<0:
            bound=floor(-constant/coefficient)
            hi=bound if hi is None else min(hi,bound)
        elif constant<0:
            return False
    if lo is None or hi is None or hi-lo>100_000:
        return True
    for x in range(lo,hi+1):
        if not lower or not upper:
            return True
        if max(ceil(a*x+b) for a,b in lower) <= min(floor(a*x+b) for a,b in upper):
            return True
    return False



@lru_cache(maxsize=None)
def fixed_shells(gram, prime, stop):
    """Theta coefficients in the four partial duals of the prime-fixed lattice."""
    if not gram:
        return [dict() for _ in range(4)]
    inverse = mat([list(row) for row in gram])**-1
    data = []
    for d in (1,3,4,12):
        bound = 2*d*stop//prime
        limits = [isqrt(int(p.floor(bound*inverse[i,i]))) for i in range(len(gram))]
        coefficients = defaultdict(int)
        for v in product(*(range(-x,x+1) for x in limits)):
            if not any(v):
                continue
            pairings = [sum(x*y for x,y in zip(row,v)) for row in gram]
            if any(x%d for x in pairings):
                continue
            norm = sum(x*y for x,y in zip(pairings,v))
            if norm > bound:
                continue
            assert (prime*norm)%(2*d)==0
            coefficients[prime*norm//(2*d)] += 1
        data.append(coefficients)
    return data

def possibilities(rank, a, s, prime, fixed_bound, gram=None):
    cutoff = rank+4 if fixed_bound is None else fixed_bound
    fixed = fixed_shells(gram,prime,rank+3) if gram is not None else None
    for coset in (False, True):
        pivots, redundant, count, rest, indices, transformed = theta_system(rank, a%2, coset)
        u = p(3)**(a//2)
        v = p(2)**((s-rank)//2)
        patterns = ((0,0),(2,0),(-2,0),(0,2),(0,-2)) if coset else ((),)
        for sign3, sign4 in product((1,-1),repeat=2):
            scale = (1,sign3*u,sign4*v,u*v)
            for a2,a6 in product(patterns,repeat=2):
                rhs = ([1/p(scale[i//8]) if i < 32 and i%8 == 0 else 0
                        for i in range(count-4*coset)] + [w/u for w in a2] + list(a6))
                given = [rhs[i] for i in pivots]
                missing = transformed.nrows()-len(given)
                zero_free = col(given+[0]*missing)
                other = tr(rest)*zero_free if redundant else []
                weights = [scale[h] for h,j in indices]
                base = [w*z for w,z in zip(weights,tr(transformed)*zero_free)]
                linear = [list(rest[i][len(given):]) for i in range(rest.ncols())]
                linear += [[weights[i]*z for z in transformed[i][len(given):]]
                           for i in range(transformed.ncols())]
                offsets = list(other)+base
                checks = [(j,0,rhs[i]) for j,i in enumerate(redundant)]
                if s == rank:
                    # T4 = F and T12 = T3 when the Gram pairing is even.
                    step = len(indices)//4
                    for i in range(2*step):
                        a_index, b_index = i, i+2*step
                        checks.append((len(offsets),0,0))
                        offsets.append(base[a_index]-base[b_index])
                        linear.append([x-y for x,y in zip(linear[len(other)+a_index],
                                                         linear[len(other)+b_index])])
                for i,(h, n) in enumerate(indices):
                    use_orbits = fixed is not None or n < cutoff
                    target = fixed[h].get(n,0) if fixed is not None else 0
                    divisor = 2 * (prime if use_orbits else 1)
                    checks.append((i+len(other),divisor,target))
                positivity = []
                if missing and gram is not None and rank==42:
                    positivity = list(range(len(other),len(other)+len(base)))
                    step=len(indices)//4
                    for i in range(2*step):
                        positivity.append(len(offsets))
                        offsets.append(base[i]-base[i+2*step])
                        linear.append([x-y for x,y in zip(linear[len(other)+i],linear[len(other)+i+2*step])])
                if not congruences(offsets,linear,checks,positivity):
                    continue
                if not missing:
                    if any(z < 0 for z in base):
                        continue
                    step = len(indices)//4
                    if any(base[j+2*step] > base[j] for j in range(2*step)):
                        continue
                yield (coset,sign3,sign4,a2,a6)


def main():
    double_a2 = ((4,-2),(-2,4))
    a2_squared = ((2,-1,0,0),(-1,2,0,0),(0,0,2,-1),(0,0,-1,2))
    for rank, a, s, fixed_gram in [
        (44,22,40,a2_squared),
        (42,20,32,((2,0),(0,2))),
        (42,21,32,((2,0),(0,6))),
        (42,21,32,double_a2),
    ]:
        print("Full order-11 fixed theta",rank,a,s,fixed_gram,
              list(possibilities(rank,a,s,11,None,fixed_gram)),flush=True)
    for prime, rank, fixed_bound in [(7,36,None),(11,36,11),(11,40,None),(11,42,11)]:
        survivors = defaultdict(list)
        for a,s in limits(rank):
            if rank==36 and (a,s)!=(18,36):
                continue
            if prime==11 and rank==40 and (a%10 or s%10):
                continue
            if prime==11 and rank==42 and (a%10>2 or s%10>2):
                continue
            for witness in possibilities(rank,a,s,prime,fixed_bound):
                survivors[(a,s)].append(witness)
        print(prime,rank,fixed_bound, [(det,len(w)) for det,w in survivors.items()],flush=True)


if __name__ == "__main__":
    main()
