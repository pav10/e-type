"""Rank-84 characters for C11 times an elementary abelian 3-group."""
from collections import Counter
from itertools import product


def rays(rank):
    return [v for v in product(range(3), repeat=rank)
            if any(v) and next(t for t in v if t) == 1]


def compositions(total, slots):
    if slots == 0:
        if not total:
            yield ()
        return
    for value in range(total+1):
        for tail in compositions(total-value, slots-1):
            yield (value, *tail)


def enumerate_characters(rank):
    directions = rays(rank)
    orthogonal = [
        [i for i,d in enumerate(directions) if sum(x*y for x,y in zip(d,g))%3 == 0]
        for g in directions
    ]
    for a0 in range(0,9,2):
        for a in compositions((8-a0)//2, len(directions)):
            if any(all(not a[i] or i in kernel for i in range(len(a))) for kernel in orthogonal):
                continue
            for f0 in range(0,min(a0,4)+1,2):
                for b in compositions((4-f0)//2, len(directions)):
                    if any(x>y for x,y in zip(b,a)):
                        continue
                    ranks = [10*a0+f0+sum(20*a[i]+2*b[i] for i in kernel) for kernel in orthogonal]
                    if any(r and not 22<=r<=48 for r in ranks):
                        continue
                    yield a0,f0,tuple(zip(a,b)),ranks


def main():
    totals = []
    for rank in (2,3):
        cases = list(enumerate_characters(rank))
        canonical = Counter((a0,f0,tuple(sorted(pairs,reverse=True))) for a0,f0,pairs,ranks in cases)
        totals.append((len(cases),len(canonical)))
        print("3-rank",rank,"labeled characters",len(cases),"patterns",len(canonical))
        for row,count in sorted(canonical.items()):
            print(row,count)
    assert totals == [(42,4),(0,0)]


if __name__ == "__main__":
    main()
