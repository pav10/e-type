"""Congruence checks for commuting prime-order elements and involutions."""
import argparse
from functools import lru_cache
from fractions import Fraction
from math import ceil, floor
from itertools import product
from math import lcm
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
def theta_system(rank, parity, coset, deep=False):
    depth = (4 if deep else 2) if coset else 0
    start = list(eta_lists(rank, parity, depth, rank + 4))
    degree = len(start)
    constraints = [(h, j) for h in range(4) for j in range(8)]
    if not coset:
        constraints.extend((h, j) for h in (2, 3) for j in range(9, 30, 2))
    columns = [col([form[h][j] for form in start]) for h, j in constraints]
    if coset and not deep:
        columns.extend(col(row) for row in extra(rank, parity))
    initial = p.Mat(columns)
    pivots = [int(i)-1 for i in p.matindexrank(initial)[1]]
    indices = [(h, j) for h in range(4) for j in range(8, rank+4)]
    coeff = [col([form[h][j] for form in start]) for h, j in indices]
    if deep:
        assert parity==0
        h2=3*rank//4-4
        h6=rank//4-4
        c2,c6=[],[]
        for j in range(degree):
            i=min(j,h2)
            c2.append(p(2)**rank*p(12)**(-i)*p(-4)**(i-j) if i==h2 else 0)
            c6.append(p(2)**rank*p(4)**(-j) if j-i==h6 else 0)
        coeff.extend([col(c2),col(c6)])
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
    if not inequalities:
        return True
    if len(inequalities[0]) == 2:
        low = [ceil(-a/b) for a,b in inequalities if b>0]
        high = [floor(-a/b) for a,b in inequalities if b<0]
        return not low or not high or max(low) <= min(high)
    if len(inequalities[0]) != 3:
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



def possibilities(rank, a, s, quaternion=False):
    for coset in (False, True):
        deep = bool(coset and quaternion)
        pivots, redundant, count, rest, indices, transformed = theta_system(rank, a%2, coset,deep)
        ordinary_len=len(indices)
        u = p(3)**(a//2)
        v = p(2)**((s-rank)//2)
        patterns = (((),) if quaternion else ((0,0),(2,0),(-2,0),(0,2),(0,-2))) if coset else ((),)
        for sign3, sign4 in product((1,-1),repeat=2):
            scale = (1,sign3*u,sign4*v,u*v)
            for a2,a6 in product(patterns,repeat=2):
                rhs = ([1/p(scale[i//8]) if i < 32 and i%8 == 0 else 0
                        for i in range(count-4*(coset and not deep))] + [w/u for w in a2] + list(a6))
                given = [rhs[i] for i in pivots]
                missing = transformed.nrows()-len(given)
                zero_free = col(given+[0]*missing)
                other = tr(rest)*zero_free if redundant else []
                weights = [scale[h] for h,j in indices] + ([u,1] if deep else [])
                base = [w*z for w,z in zip(weights,tr(transformed)*zero_free)]
                linear = [list(rest[i][len(given):]) for i in range(rest.ncols())]
                linear += [[weights[i]*z for z in transformed[i][len(given):]]
                           for i in range(transformed.ncols())]
                offsets = list(other)+base
                checks = [(j,0,rhs[i]) for j,i in enumerate(redundant)]
                if s == rank:
                    # T4 = F and T12 = T3 when the Gram pairing is even.
                    step = ordinary_len//4
                    for i in range(2*step):
                        a_index, b_index = i, i+2*step
                        checks.append((len(offsets),0,0))
                        offsets.append(base[a_index]-base[b_index])
                        linear.append([x-y for x,y in zip(linear[len(other)+a_index],
                                                         linear[len(other)+b_index])])
                for i in range(ordinary_len):
                    checks.append((i+len(other),8 if quaternion else 2,0))
                positivity = []
                if deep:
                    for j in range(ordinary_len,ordinary_len+2):
                        checks.append((j+len(other),8,0))
                        for sign in (-1,1):
                            positivity.append(len(offsets))
                            offsets.append(2*rank+sign*base[j])
                            linear.append([sign*z for z in linear[j+len(other)]])
                if missing:
                    positivity.extend(range(len(other),len(other)+ordinary_len))
                    step=ordinary_len//4
                    for i in range(2*step):
                        positivity.append(len(offsets))
                        offsets.append(base[i]-base[i+2*step])
                        linear.append([x-y for x,y in zip(linear[len(other)+i],linear[len(other)+i+2*step])])
                if not congruences(offsets,linear,checks,positivity):
                    continue
                if not missing:
                    if any(z < 0 for z in base[:ordinary_len]):
                        continue
                    step = ordinary_len//4
                    if any(base[j+2*step] > base[j] for j in range(2*step)):
                        continue
                yield (coset,sign3,sign4,a2,a6)



def main():
    data = {}
    for rank in (40,44,48):
        records=[]
        for a,s in limits(rank):
            if s > 84-rank or a%4:
                continue
            vals=list(possibilities(rank,a,s,quaternion=True))
            if vals:
                records.append([a,s,vals])
        data[str(rank)] = records
        print(rank,[(a,s,len(v))for a,s,v in records],flush=True)
    import json
    Path(__file__).with_name('quaternion-theta.json').write_text(json.dumps(data,indent=2)+"\n")

if __name__=='__main__':
    main()
