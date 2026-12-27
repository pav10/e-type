"""Involution theta tests for the 223 PGL2(7) candidates (../psl2-7/candidates.json, key 'L3(2).2').

(0) Restriction: a character whose restriction to PSL2(7) is excluded (step B, or gauss_theta.py with G = 4) is excluded.
(1) Inner involution z: C(z) = D16 contains x of order 8 with x^4 = z.  On B (the -1 eigenlattice of z), x^4 = -1, so
    B (x) Q is a Q(zeta_8)-space (rank B = 0 mod 4) and <x> (order 8) acts freely on B, its partial duals and the
    characteristic half-cosets: the bundle's order-8 theta test (`possibilities(..., 8)`, as for Q8 in U3(3)).
    3-exponent e = 0 mod 4: x^4 + 1 = (x^2+x+2)(x^2+2x+2) mod 3, the two factors are swapped by x -> x^-1 (the adjoint),
    so the 3-discriminant is D1 + D2 with D1, D2 isotropic, dual to each other, and F_9-spaces.
    Glue: B* free over Z_2[zeta_8] of rank m = rank B / 4, so s <= min(m,f) + min(m,g) + 2 min(m,h), with f, g, h the
    multiplicities of x = 1, -1, +-i on A (min over the two classes of order 8).  A gets the plain test; same s.
(2) Outer involution w: plain matched-exponent test on both eigenlattices (no element of order 4 squares to w).
Exponents e are read off the mod-3 radical choices kept by the PGL2(7) screen."""
import json, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent; ROOT = HERE.parent
sys.argv = [sys.argv[0]]
from gauss_theta import passes, limits, parse_groups, screen

group = next(g for g in parse_groups(ROOT/'psl2-7/tables.log') if g[1] == 'L3(2).2')
name, table, order, orders, sizes, rows, brauer = group
assert orders == [1, 2, 3, 4, 7, 2, 6, 8, 8] and brauer[0] == [1, 2, 4, 7, 2, 8, 8]
Z, W, U4, X8 = 1, 5, 3, (7, 8)                 # inner involution, outer involution, order 4, order 8 classes
dims = [v[0] for v in brauer[4]]; fz = [v[1] for v in brauer[4]]; fw = [v[4] for v in brauer[4]]
labels = [1, 2, 3, 4, 6, 7, 8, 9]
cand = json.load(open(ROOT/'psl2-7/candidates.json'))['L3(2).2']['multiplicities']
stepB = {(0, 6, 3), (1, 5, 3), (5, 1, 3), (6, 0, 3), (4, 2, 3)}
psl_ex = json.load(open(HERE/'result_G4.json'))['excluded']


def test(rb, exps, free, cap):
    ra = 84-rb; ok = []
    LB, LA = set(limits(rb)), set(limits(ra))
    for e in exps:
        if free == 8 and e % 4: continue
        aB = min(e, rb-e); comp = 42-e; aA = min(comp, ra-comp)
        for s in range(rb % 2, min(rb, cap)+1, 2):
            if (aB, s) not in LB or (aA, s) not in LA: continue
            if ra == 36 and not (s == 36 and e == 24): continue
            if passes(rb, aB, s, free) and passes(ra, aA, s, 2): ok.append((e, s))
    return ok


survivors = screen(group)['survivors']
seen = 0; out = {}; keep = []
for row in survivors:
    m = {ids[0]: c for ids, c in row['components']}
    vec = [m.get(j, 0) for j in labels]
    if vec not in cand: continue
    seen += 1
    p, q, a, h, d1, d2, r, s_ = vec
    base = [p+q, a, 2*h, d1+d2, r+s_]
    ch = [sum(c*rw[2][i] for c, rw in zip(vec, rows)) for i in range(len(orders))]
    why = None
    if (base[0], base[3], base[4]) in stepB: why = 'restriction: step B'
    elif base in psl_ex: why = 'restriction: PSL2(7) involution test'
    quot = row['quotients']
    if why is None:
        rb = (84-ch[Z])//2; ra = 84-rb
        if rb % 4: why = f'inner: rank B = {rb} not divisible by 4'
        else:
            mm = rb//4; caps = []
            for c in X8:
                f = (84+ch[Z]+2*ch[U4]+4*ch[c])//8; g = f-ch[c]; hh = (84+ch[Z]-2*ch[U4])//8
                assert f+g+2*hh == ra
                caps.append(min(mm, f)+min(mm, g)+2*min(mm, hh))
            exps = sorted({sum((d-f)*x for d, f, x in zip(dims, fz, qq)) for qq in quot})
            okz = test(rb, exps, 8, min(caps))
            if not okz: why = f'inner: rank B {rb}, glue cap {min(caps)}, exponents {exps}: no (e, s) passes'
    if why is None:
        rbw = (84-ch[W])//2
        expw = sorted({sum((d-f)*x for d, f, x in zip(dims, fw, qq)) for qq in quot})
        okw = test(rbw, expw, 2, rbw)
        if not okw: why = f'outer: rank B {rbw}, exponents {expw}: no (e, s) passes'
    if why: out[json.dumps(vec)] = why
    else: keep.append(vec)
    print(vec, 'base', base, '->', why or 'passes', flush=True)
assert seen == 223
from collections import Counter
print('reasons:', dict(Counter(w.split(':')[0] + (':' + w.split(':')[1] if w.startswith('restriction') else '') for w in out.values())))
print(f'excluded {len(out)}, remaining {len(keep)}')
print('remaining restrict to', len({tuple([p+q, a, 2*h, d1+d2, r+s]) for p, q, a, h, d1, d2, r, s in keep}), 'base characters')
(HERE/'result_pgl27.json').write_text(json.dumps(dict(excluded=out, remaining=keep), indent=0) + '\n')
