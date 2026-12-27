"""k = 0, glue exponent 4: data whose involution sigma = 2E - 1 maps K to an r-neighbour K' (r >= 1).

Facts (../psl2-7-build/PLAN_k0.md): if Gamma = K/(N1+N7) has exponent 4 then 2 sigma is integral, K' = sigma K is an
even lattice isometric to K with 2K ⊂ M = K ∩ K', K/M = (Z/2)^r, and sigma is an involution in Aut(M) swapping K and K'.
Conversely each such sigma gives E = (1 + sigma)/2 with 4E integral.  This module: given K' (basis rows in K coords,
rational), enumerate Aut(M) explicitly (pari qfauto + closure), keep the involutions g with gK = K', reduce them by
conjugation under a subgroup of Aut(M) ∩ Aut(K) ∩ Aut(K'), and return sigma in K coordinates (row convention x -> x sigma)."""
import json, numpy as np, time
from fractions import Fraction
import cypari2
pari = cypari2.Pari()
try: pari.allocatemem(2*10**9)
except Exception: pass
B = np.array(json.load(open(__file__.rsplit('/', 1)[0] + '/gram.json')), dtype=np.int64)
M_ = lambda a: pari.matrix(len(a), len(a[0]), [int(x) for r in a for x in r])
L_ = lambda m: [[int(m[i, j]) for j in range(m.ncols())] for i in range(m.nrows())]
def hnf_rows(gens):
    H = pari.mathnf(M_(np.array(gens, dtype=object).T.tolist())); return np.array(L_(H), dtype=np.int64).T
def involutions_swapping(Kp2, maxorder=5*10**5, log=print):
    """Kp2: integer rows generating 2K' (in K coords).  Returns (list of sigma as 2*sigma integer matrices in K coords,
    info)."""
    Kp2 = hnf_rows(Kp2)                                   # basis of 2K'
    # M = K ∩ K' : x in K with 2x in 2K'
    I = np.eye(12, dtype=np.int64)
    # K ∩ K' = { x in Z^12 : x in K' } ; K' = (1/2) Kp2 ; solve via pari: intersection of lattices Z^12 and Kp2/2
    # M = K ∩ K' = { y C / 2 : y C ≡ 0 mod 2 }, C = basis of 2K'
    Y = pari('(C)->my(k=matsolvemod(C~,2,0,1)[2]); mathnf(concat(k, 2*matid(12)))')(M_(Kp2.tolist()))
    Y = np.array(L_(Y), dtype=np.int64).T                     # rows
    Mb = hnf_rows((Y@Kp2)//2) if ((Y@Kp2) % 2 == 0).all() else None
    assert Mb is not None
    GM = Mb@B@Mb.T
    A = pari.qfauto(M_(GM.tolist())); order = int(A[0])
    gens = [np.array(L_(g), dtype=np.int64).T for g in A[1]]   # pari: columns -> row action matrices
    for g in gens: assert (g@GM@g.T == GM).all()
    if order > maxorder:
        Mbi = np.array(L_(M_(Mb.tolist())**-1*2), dtype=np.int64)
        Kpin = Kp2@Mbi; assert (Kpin % 2 == 0).all()
        return via_gap(gens, order, (I@Mbi) % 2, (Kpin//2) % 2, Mb, Mbi, GM)
    # closure
    t0 = time.time(); seen = {I.tobytes(): I}; fr = [I]
    while fr:
        nf = []
        for X in fr:
            for g in gens:
                Y = X@g
                if Y.tobytes() not in seen: seen[Y.tobytes()] = Y; nf.append(Y)
        fr = nf
    assert len(seen) == order, (len(seen), order)
    G = np.array(list(seen.values()), dtype=np.int64)         # (n,12,12), M coords, row action
    # K and K' in M coords: K basis = I (K coords) -> M coords = I @ Mb^-1 ; K' basis = Kp2/2 @ Mb^-1
    Mbi = np.array(L_(M_(Mb.tolist())**-1*2), dtype=np.int64)   # 2*Mb^-1 (K ⊂ (1/2)M)
    Kin = (I@Mbi)                                              # 2*(K basis in M coords)
    Kpin = (Kp2@Mbi)                                           # 4*(K' basis in M coords) -> use mod 4? K' ⊂ (1/2)M too
    assert (Kpin % 2 == 0).all(); Kpin //= 2                   # 2*(K' basis in M coords)
    # membership of 2x (x in (1/2)M) in 2K': 2K' ⊃ 2M; test via F2 subspace spanned by Kpin mod 2
    def rref2(X):
        X = X.copy() % 2; r = 0; piv = []
        for c in range(X.shape[1]):
            p = next((i for i in range(r, len(X)) if X[i, c]), None)
            if p is None: continue
            X[[r, p]] = X[[p, r]]
            for i in range(len(X)):
                if i != r and X[i, c]: X[i] ^= X[r]
            piv.append(c); r += 1
        return X[:r], piv
    Rp, pivp = rref2(Kpin)
    def in_span(Y):    # Y: (n,12) mod 2 rows; reduce by Rp
        Y = Y.copy() % 2
        for row, c in zip(Rp, pivp):
            Y ^= np.outer(Y[:, c], row)
        return ~(Y.any(axis=1))
    ok = np.ones(len(G), dtype=bool)
    for k in Kin:
        img = np.einsum('j,njk->nk', k, G) % 2
        ok &= in_span(img)
    sq = np.einsum('nij,njk->nik', G[ok], G[ok])
    inv = ok.copy(); inv[ok] = (sq == I).all(axis=(1, 2))
    S = G[inv]
    # stabiliser of K and K' (for conjugation reduction)
    Rk, pivk = rref2(Kin)
    def stab_both(X):
        o = np.ones(len(X), dtype=bool)
        for k in Kin: o &= in_span(np.einsum('j,njk->nk', k, X) % 2)    # X K ⊂ K'?  (no: want X K = K)
        return o
    # elements fixing K: X K ⊂ K  <=>  images of Kin in span(Kin) mod 2
    def in_spanK(Y):
        Y = Y.copy() % 2
        for row, c in zip(Rk, pivk): Y ^= np.outer(Y[:, c], row)
        return ~(Y.any(axis=1))
    fixK = np.ones(len(G), dtype=bool); fixKp = np.ones(len(G), dtype=bool)
    for k in Kin: fixK &= in_spanK(np.einsum('j,njk->nk', k, G) % 2)
    for k in Kpin: fixKp &= in_span(np.einsum('j,njk->nk', k, G) % 2)
    Cgrp = G[fixK & fixKp]
    rng = np.random.default_rng(0)
    Cg = Cgrp[rng.choice(len(Cgrp), min(40, len(Cgrp)), replace=False)]
    # conjugation orbits of S under <Cg>
    idx = {s.tobytes(): i for i, s in enumerate(S)}; par = list(range(len(S)))
    def find(a):
        while par[a] != a: par[a] = par[par[a]]; a = par[a]
        return a
    Cgi = np.array([np.round(np.linalg.inv(c)).astype(np.int64) for c in Cg])
    for i, s in enumerate(S):
        for c, ci in zip(Cg, Cgi):
            j = idx[(ci@s@c).tobytes()]; a, b = find(i), find(j)
            if a != b: par[a] = b
    reps = sorted(set(find(i) for i in range(len(S))))
    # back to K coords: sigma_K = Mb^-1 g Mb  (row action on K coords: x -> x Mb^-1 g Mb) ; return 2*sigma_K
    out = []
    for i in reps:
        s2 = Mbi@S[i]@Mb                                  # = 2 * sigma_K
        out.append(s2)
    return out, dict(order=order, n_swap_inv=int(len(S)), stab_both=int(len(Cgrp)), classes=len(reps), closure_s=round(time.time()-t0, 1))
def via_gap(gens, order, Kin2, Kpin2, Mb, Mbi, GM):
    """Large Aut(M): H = Stab_{Aut M}({K, K'}) in GAP (action on M/2M), classes of involutions of H swapping K, K'.
    (K, sigma) ~ (K', sigma) ~ (K, h sigma h^-1) for h in H, so H-class representatives suffice."""
    import subprocess, tempfile, os
    tmp = tempfile.mkdtemp(dir=os.environ.get('K0TMP', '/tmp'))
    g = '[' + ','.join(str(x.tolist()) for x in gens) + ']'
    b = 2
    while True:
        V = np.array(L_(pari('(G,b)->qfminim(G,b,,0)[3]')(M_(GM.tolist()), b)), dtype=np.int64).T
        if len(V) and np.linalg.matrix_rank(V.astype(float)) == 12: break
        b += 2
    vecs = '[' + ','.join(str(v.tolist()) for v in np.vstack([V, -V])) + ']'
    script = f"""G:=Group({g});; F:=GF(2);; vecs:={vecs};;
hom:=ActionHomomorphism(G,vecs,OnRight);; P:=Image(hom);; Print(\"|P| \", Size(P), \"\\n\");
UK:=Subspace(F^12,{Kin2.tolist()}*One(F));; UKp:=Subspace(F^12,{Kpin2.tolist()}*One(F));;
act:=function(U,p) local m; m:=PreImagesRepresentative(hom,p); return Subspace(F^12, List(BasisVectors(Basis(U)), v->v*(m*One(F)))); end;;
O:=Orbit(P,UK,act);; a:=ActionHomomorphism(P,O,act);; Q:=Image(a);;
i:=Position(O,UK);; j:=Position(O,UKp);;
H:=PreImage(a, Stabilizer(Q,Set([i,j]),OnSets));;
cl:=Filtered(ConjugacyClasses(H), c->Order(Representative(c))=2 and i^Image(a,Representative(c))=j);;
reps:=List(cl, c->PreImagesRepresentative(hom,Representative(c)));;
Print(\"ORDER \", Size(P), \" H \", Size(H), \" classes \", Length(reps), \"\\n\");
PrintTo(\"{tmp}/out.txt\", reps, \"\\n\");
QUIT;
"""
    open(f'{tmp}/s.g', 'w').write(script)
    r = subprocess.run(['gap', '-q', '-o', '8g', '-b', f'{tmp}/s.g'], stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=7200)
    import re as _re, json as _json
    txt = open(f'{tmp}/out.txt').read()
    reps = _json.loads(_re.sub(r'\s+', '', txt))
    out = []
    for X in reps:
        X = np.array(X, dtype=np.int64)
        assert (X@X == np.eye(12, dtype=np.int64)).all()
        out.append(Mbi@X@Mb)
    return out, dict(order=order, gap=r.stdout.strip()[-200:], classes=len(out))
def datum_from_sigma(s2):
    """s2 = 2 sigma (K coords, integer).  Returns T = 8E - 1 = 4 sigma + 3 (integer) if 4E integral etc."""
    T = 2*s2 + 3*np.eye(12, dtype=np.int64)
    return T
