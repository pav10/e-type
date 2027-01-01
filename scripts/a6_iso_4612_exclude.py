"""4612 = 2*chi56 (chi56 of degree 32) of 2^(1+6)_-.2^4.A5 is impossible.

Class N = N_50 (2-adic; unique class at odd primes), gamma'(N)^2 = 1 exactly, 8 End(N) <= Gamma (m_50 = 3).  Normalise
Lambda_out(N, L) = Z_2^2, M~ = N (x) Z_2^2, so End(N) L = M~ and 8M~ <= L.  With T_2 = {y : 4y in Gamma}, L >= 4 T_2 L + 8M~.
The reduction Lbar = (L + 2M~)/2M~ is a Gamma-bar-submodule of Nbar^2 not contained in any line Nbar (x) w (else Lambda_out is
not Z_2^2), hence contains a minimal such submodule V.  For all 25 minimal V (from the 1009 submodules of Nbar^2):
Tbar_2 V = Nbar^2.  Hence T_2 L + 2M~ = M~, so 4M~ <= L, Lambda_in >= 4 Lambda_out, spread <= 16, and Theorem I gives
min L * min L^# <= (4/3) * 1 * 16 = 64/3 < 64.8.
"""
import json, ast, sys, pickle
P = pickle.load(open('/tmp/claude-0/s/163932664219/scratchpad/a8/layers_50.pkl', 'rb'))
T2 = P['layers'][2]          # vectors of length 1024, row-major 32x32 (entry (i,k) at 32*i+k)
def rank(vs):
    piv = {}; r = 0
    for v in vs:
        while v:
            h = v.bit_length() - 1
            if h in piv: v ^= piv[h]
            else: piv[h] = v; r += 1; break
    return r
def apply(t, a):   # t as list of 1024 bits, a as int bitmask (bit k = coordinate k); returns bitmask of t*a
    out = 0
    for i in range(32):
        row = t[32 * i: 32 * i + 32]
        s = 0
        for k in range(32):
            if row[k] and (a >> k) & 1: s ^= 1
        if s: out |= 1 << i
    return out
Trows = [[sum(t[32 * i + k] << k for k in range(32)) for i in range(32)] for t in T2]   # row bitmasks
def tapply(tr, a): return sum((bin(tr[i] & a).count('1') & 1) << i for i in range(32))
def crit(a, b):
    im = [tapply(tr, a) | (tapply(tr, b) << 32) for tr in Trows]
    R = rank(im)
    lo = rank([v >> 32 for v in im]); hi = rank([v & (2**32 - 1) for v in im]); sm = rank([(v >> 32) ^ (v & (2**32 - 1)) for v in im])
    return (R - lo == 32) or (R - hi == 32) or (R - sm == 32), (R, R - lo, R - hi, R - sm)
subs = []
for line in open('research/rank84-rank96/routeA/a6_iso_4612_n2subs.txt'):
    line = line.strip()
    if not line: continue
    B = ast.literal_eval(line)
    subs.append([(sum(v[k] << k for k in range(32)), sum(v[32 + k] << k for k in range(32))) for v in B])
def span(vs):
    piv = {}
    for v in vs:
        while v:
            h = v.bit_length() - 1
            if h in piv: v ^= piv[h]
            else: piv[h] = v; break
    return piv
def contains(piv, v):
    while v:
        h = v.bit_length() - 1
        if h not in piv: return False
        v ^= piv[h]
    return True
M32 = 2 ** 32 - 1
def in_line(S):
    return any(all((a, b) == (a, 0) for a, b in S) for _ in [0]) or all(a == 0 for a, b in S) or all(a == b for a, b in S)
vecs = [[a | (b << 32) for a, b in S] for S in subs]
spans = [span(v) for v in vecs]
adm = [i for i, S in enumerate(subs) if S and not in_line(S)]
dims = {i: len(spans[i]) for i in range(len(subs))}
def subset(i, j): return all(contains(spans[j], v) for v in vecs[i])   # S_i <= S_j
minimal = [i for i in adm if not any(j != i and dims[j] < dims[i] and subset(j, i) for j in adm)]
print('submodules', len(subs), 'admissible', len(adm), 'minimal admissible', len(minimal), 'dims', sorted(dims[i] for i in minimal))
allok = True
for i in minimal:
    im = [tapply(tr, a) | (tapply(tr, b) << 32) for tr in Trows for a, b in subs[i]]
    R = rank(im)
    lo = rank([v >> 32 for v in im]); hi = rank([v & M32 for v in im]); sm = rank([(v >> 32) ^ (v & M32) for v in im])
    ok = (R - lo == 32) or (R - hi == 32) or (R - sm == 32)
    allok &= ok
    pass  # print('V dim', dims[i], 'dim T2.V', R, 'line intersections', (R - lo, R - hi, R - sm), 'OK' if ok else 'FAIL')
print('ALL MINIMAL ADMISSIBLE PASS' if allok else 'SOME FAIL')
out = {'class': 50, 'gamma_prime_sq': 1, 'conductor_m': 3, 'dims_Tbar': {j: len(P['layers'][j]) for j in range(4)},
       'submodules_Nbar2': len(subs), 'admissible': len(adm), 'minimal_admissible': len(minimal), 'all_pass': allok,
       'spread_bound': 16, 'theorem_I_bound': '64/3', 'verdict': '4612 impossible' if allok else 'not proved'}
json.dump(out, open('results/a6_iso_4612_verdict.json', 'w'), indent=1); print(out)
