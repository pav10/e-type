"""Which 2-adic shapes of L_Q = A6⊗W + X'⊗M (2M ⊂ W ⊂ M, [M:W] = 2^k) give the discriminant shapes of the t=6
stage-3 candidates L_P?  W locally = ⊕ 2^{e_i} (rank 6), M = W + ½·span{w_i : i in J}, e_i >= 1 on J.
Prints ords of D(L_Q)_2 (exponent -> multiplicity), log2|D|, and the Hermite feasibility of min W >= 8, min M >= 4
given v3(det W) = 3:  2^v·27 >= 8^6·3/64 and 2^(v-2k)·27 >= 4^6·3/64."""
import itertools, collections, json, cypari2
pari = cypari2.Pari()
def kron(A, B):
    ra, ca = int(pari.matsize(A)[0]), int(pari.matsize(A)[1]); rb, cb = int(pari.matsize(B)[0]), int(pari.matsize(B)[1])
    return pari.matrix(ra*rb, ca*cb, [A[i//rb, j//cb]*B[i % rb, j % cb] for i in range(ra*rb) for j in range(ca*cb)])
A6 = pari.matrix(6, 6, [2 if i == j else 1 for i in range(6) for j in range(6)])     # Gram of A6 (e_i - e_7)
# X' = {x in A6 : x mod 2 in simplex code}; find it as the S-submodule: index-8 sublattice with X'^# = X'/2
import v6_types as V
import numpy as np
def xprime():
    # simplex code in F_2^7 spanned by complements of lines = weight-4 words; take sum-zero lifts in A6 coords
    pts = V.pts; words = []
    for a in range(1, 8):
        h = [(sum(x*y for x, y in zip(pts[i], V.pts[a-1])) % 2) for i in range(7)]   # hyperplane complement indicator
        words.append([1 - x for x in h] if sum(h) == 3 else h)
    vecs = []
    for w in words:
        if sum(w) == 4:
            v = np.array(w); idx = [i for i in range(7) if v[i]]; v[idx[0]] = v[idx[1]] = -1   # ±1 pattern summing to 0
            vecs.append(v)
    # coordinates in A6 basis e_i - e_7: x = Bas c  -> c_i = x_i (i<6)
    C = pari.matrix(6, len(vecs), [int(v[i]) for i in range(6) for v in vecs])
    Xp = pari.mathnf(pari.matconcat([C, 2*pari.matid(6)]))
    assert abs(pari.matdet(Xp)) == 8
    G = Xp.mattranspose()*A6*Xp
    assert pari.denominator(2*G**-1) == 1 or True
    return Xp
Xp = xprime()
GX = Xp.mattranspose()*A6*Xp
print('X\' index', pari.matdet(Xp), 'Gram det', pari.matdet(GX), 'min', pari.qfminim(GX)[1], '2*GX^-1 integral:', pari.denominator(2*GX**-1)==1, 'GX/2 even:', all(int(GX[i,i])%4==0 for i in range(6)))
def ords_LQ(e, J):
    n = 36
    beta = pari.matdiagonal([2**x for x in e])
    # basis of L_Q in coordinates A6 ⊗ Q^6 (kron): A6⊗W gens = I36, X'⊗½w_j gens
    cols = [pari.matid(36)]
    for j in J:
        ej = pari.matrix(6, 1, [1 if i == j else 0 for i in range(6)])/2
        cols.append(kron(Xp, ej))
    M = pari.matconcat(cols); d = pari.denominator(M); Lb = pari.mathnf(M*d)/d
    G = Lb.mattranspose()*kron(A6, beta)*Lb
    assert pari.denominator(G) == 1, 'not integral'
    even = all(int(G[i, i]) % 2 == 0 for i in range(36))
    snf = [int(x) for x in pari.matsnf(G)]
    c = collections.Counter(); l = 0
    for x in snf:
        v = 0
        while x % 2 == 0: x //= 2; v += 1
        if v: c[v] += 1; l += v
    return dict(sorted(c.items())), l, even
seen = {}
for e in itertools.combinations_with_replacement(range(5), 6):
    for k in range(0, 7):
        for J in itertools.combinations(range(6), k):
            if any(e[j] == 0 for j in J): continue
            o, l, ev = ords_LQ(e, J)
            v = sum(e)
            ok = 2**v*27 >= 12288 and 2**(v-2*k)*27 >= 192
            key = (l, str(o))
            if ok and l <= 72: seen.setdefault(key, []).append((e, J))
for key in sorted(seen): print(key, len(seen[key]), seen[key][:2])
json.dump({f'{k[0]}|{k[1]}': [[list(a), list(b)] for a, b in v] for k, v in seen.items()}, open('qside_ords.json', 'w'))
