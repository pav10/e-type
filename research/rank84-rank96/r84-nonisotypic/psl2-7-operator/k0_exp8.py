"""k = 0, glue exponent 8, t = 3 (PLAN_k0.md §4, Lemma B).

An exponent-8 datum E on K gives X = ker(F mod 2) + FK/2 (F = 8E), a 2-neighbour of K in genus(K) on which E has
exponent <= 4.  So: for every class X of genus(K) (data_k0/genus.json, 10 classes) list the t = 3 data of exponent <= 4
on X, and for each list the 2-neighbours K~ = X^U + W~/2 (U totally singular in X/2X, dim rho <= 3, U ⊂ ker(4E mod 2),
W~ an even lift), keeping those with K~ ≅ K12, 8E integral on K~, and q >= 8; then the stage-2 verdict.

Pruning (both necessary because X^U ⊂ K~): no root of X and no x in X with 0 < q(x) < 8 (taken modulo N1, all 8
classes of x + N1 mod 2) may lie in X^U, i.e. for every such class c some u in U has (c, u) odd.

Usage: python3 k0_exp8.py [class indices]   -> data_k0/exp8_X<i>.json, log lines on stdout."""
import sys, json, re, os, subprocess, tempfile, time, itertools, collections
import numpy as np
import k0_neighbour as kn, k0_exp4 as ke
from k0_neighbour import pari, M_, L_, hnf_rows
import stage1
from operator_search import qmin, M
HERE = os.path.dirname(os.path.abspath(__file__))
I = np.eye(12, dtype=np.int64)
B0 = np.array(json.load(open(f'{HERE}/gram.json')), dtype=np.int64)
TMP = os.environ.get('K0TMP', '/tmp')

def gap_run(script):
    d = tempfile.mkdtemp(dir=TMP); open(f'{d}/s.g', 'w').write(script.replace('@OUT@', d))
    r = subprocess.run(['gap', '-q', '-o', '12g', '-b', f'{d}/s.g'], stdin=subprocess.DEVNULL, capture_output=True, text=True)
    return d, r.stdout

def short_vectors(G):
    b = 2
    while True:
        V = np.array(L_(pari('(G,b)->qfminim(G,b,,0)[3]')(M_(G.tolist()), b)), dtype=np.int64).T
        if len(V) and np.linalg.matrix_rank(V.astype(float)) == 12: return np.vstack([V, -V])
        b += 2

def x_side_gap(G, gens, rmax=3, trace=-6):
    """GAP: Aut(X)-orbits of totally singular subspaces (dims 1..3) of X/2X, and Aut(X)-classes of involutions of
    trace -6 (t = 3).  gens: row-action integer matrices."""
    gs = '[' + ','.join(str(g.tolist()) for g in gens) + ']'
    vecs = '[' + ','.join(str(v.tolist()) for v in short_vectors(G)) + ']'
    script = f"""B:={G.tolist()};; mats:={gs};; F:=GF(2);; H:=Group(List(mats,m->m*One(F)));;
q:=v->Int((List(v,IntFFE)*B*List(v,IntFFE))/2) mod 2;;
bil:=function(u,v) return (List(u,IntFFE)*B*List(v,IntFFE)) mod 2; end;;
V:=F^12;; pts:=Filtered(Elements(V),v->not IsZero(v));;
hom:=ActionHomomorphism(H,pts,OnRight);; Hp:=Image(hom);;
sing:=Filtered([1..Length(pts)],i->q(pts[i])=0);;
setof:=Wb->Set(List(Filtered(Elements(Subspace(V,Wb)),v->not IsZero(v)),v->Position(pts,v)));;
reps:=[[]];; allreps:=[];;
for r in [1..@RMAX@] do
  new:=[];; newsets:=[];; newstab:=[];;
  for W in reps do
    if W=[] then S:=Hp; Wset:=[]; else Wset:=setof(W); S:=Stabilizer(Hp,Wset,OnSets); fi;
    cand:=Filtered(sing,i->not i in Wset and ForAll(W,w->bil(pts[i],w)=0));;
    for o in Orbits(S,cand) do
      U:=Concatenation(W,[pts[o[1]]]);; Us:=setof(U);; St:=Stabilizer(Hp,Us,OnSets);; dup:=false;;
      for j in [1..Length(new)] do
        if Size(newstab[j])=Size(St) and RepresentativeAction(Hp,newsets[j],Us,OnSets)<>fail then dup:=true; break; fi;
      od;
      if not dup then Add(new,U); Add(newsets,Us); Add(newstab,St); fi;
    od;
  od;
  reps:=new;; Add(allreps, List(new, U->List(U, v->List(v, IntFFE))));;
od;
PrintTo("@OUT@/ts.txt", allreps, "\\n");
G:=Group({gs});; vecs:={vecs};; ph:=ActionHomomorphism(G,vecs,OnRight);; P:=Image(ph);;
cl:=Filtered(ConjugacyClasses(P), c->Order(Representative(c))=2);;
inv:=Filtered(List(cl, c->PreImagesRepresentative(ph,Representative(c))), m->TraceMat(m)=@TRACE@);;
PrintTo("@OUT@/inv.txt", inv, "\\n");
Print("ORDER ", Size(P), " involution classes ", Length(cl), " with trace @TRACE@: ", Length(inv), "\\n");
"""
    script = script.replace('@RMAX@', str(rmax)).replace('@TRACE@', str(trace))
    d, out = gap_run(script)
    rd = lambda f: json.loads(re.sub(r'\s+', '', open(f'{d}/{f}').read()))
    return rd('ts.txt'), rd('inv.txt'), out.strip()

def x_data(G, log, t=3, rmax=3):
    """t = 3 data of exponent <= 4 on X (Gram G): list of T (row convention, T G = G T^T)."""
    A = pari.qfauto(M_(G.tolist())); gens = [np.array(L_(g), dtype=np.int64).T for g in A[1]]
    for g in gens: assert (g@G@g.T == G).all()
    ts, invs, info = x_side_gap(G, gens, rmax, 2*t - 12); log(f'  |Aut X| = {A[0]}; {info}; ts orbits {[len(x) for x in ts]}')
    Ts = []
    for s in invs:
        s = np.array(s, dtype=np.int64); assert (s@G@s.T == G).all() and (s@s == I).all()
        Ts.append(('exp2', 4*s + 3*I))
    ke.B = G; kn.B = G
    for r, reps in enumerate(ts, 1):
        for wi, Wbar in enumerate(reps):
            W = np.array(Wbar, dtype=np.int64)
            for bits, Wp in ke.lifts(Wbar):
                Kp2 = hnf_rows(ke.kprime2(W, Wp)); G2 = Kp2@G@Kp2.T; assert (G2 % 4 == 0).all()
                Gp = M_((G2//4).tolist())
                if pari.qfisom(M_(G.tolist()), Gp) == 0: continue
                sig, inf = kn.involutions_swapping(Kp2)
                for s2 in sig:
                    T = 2*s2 + 3*I
                    if int(round((np.trace(T)+12)/8)) == t: Ts.append((f'exp4 r{r} W{wi} {bits}', T))
    for _, T in Ts: assert (T@G == G@T.T).all() and ((T-7*I)@(T+I) == 0).all()
    return Ts

def forbidden(G, T):
    """mod-2 classes (as ints) that must not lie in X^U: roots of X, and x + N1 for 0 < q(x) < 8."""
    out = set()
    R = np.array(L_(pari('(G)->qfminim(G,2,,0)[3]')(M_(G.tolist()))), dtype=np.int64).T
    for v in R: out.add(tuple(v % 2))
    Q = (7*I - T)@G                                  # q(x) = x Q x^T, PSD rank 9, kernel N1
    assert (Q == Q.T).all()
    K1 = pari('(Q)->matkerint(Q)')(M_(Q.tolist())); N1 = np.array(L_(K1), dtype=np.int64).T     # rows
    tt = len(N1); assert tt == int(round((np.trace(T)+12)/8))
    S = complete_basis(N1)                                   # unimodular, first 3 rows = N1 (up to GL3(Z))
    C = S[tt:]; Qc = C@Q@C.T
    V = np.array(L_(pari('(G)->qfminim(G,7,,0)[3]')(M_(Qc.tolist()))), dtype=np.int64)
    V = V.T if V.size else np.zeros((0, 12 - tt), dtype=np.int64)
    for c in V:
        x = c@C
        for e in itertools.product((0, 1), repeat=tt):
            out.add(tuple((x + np.array(e)@N1) % 2))
    out.discard(tuple([0]*12))
    return np.array(sorted(out), dtype=np.int64).reshape(-1, 12)

def complete_basis(N):
    """unimodular 12x12 integer matrix whose first rows span the primitive lattice spanned by the rows of N"""
    r = len(N); Z = np.vstack([N, np.zeros((12-r, 12), dtype=np.int64)])
    res = pari.matsnf(M_(Z.tolist()), 1); V = np.array(L_(res[1]), dtype=np.int64)
    Vi = np.array(L_(M_(V.tolist())**-1), dtype=np.int64)
    D = np.array(L_(res[2]), dtype=np.int64); U = np.array(L_(res[0]), dtype=np.int64)
    assert (U@Z@V == D).all()
    # rows of Z = U^-1 D V^-1 ; nonzero diagonal entries of D (all 1 for primitive N) pick rows of V^-1
    nz = [i for i in range(12) if D[i, i] != 0]; assert len(nz) == r and all(abs(D[i, i]) == 1 for i in nz)
    S = np.vstack([Vi[nz], Vi[[i for i in range(12) if i not in nz]]])
    assert abs(round(np.linalg.det(S.astype(float)))) == 1
    # check span
    Ui = np.array(L_(M_(S.tolist())**-1), dtype=object); co = N.astype(object)@Ui
    assert all(x == 0 for x in co[:, r:].flat)
    return S
def to_int(v): return int(''.join(str(int(a)) for a in v), 2)
def from_int(n): return np.array([(n >> (11-i)) & 1 for i in range(12)], dtype=np.int64)

def subspaces(G, Gbar, Fb, log, Cgens=(), rho=3):
    """totally singular U ⊂ ker(Gbar) of dim 1..3 avoiding the forbidden classes; yields bases (lists of int points)."""
    pts = np.array([from_int(n) for n in range(1, 4096)])
    ok = ((np.einsum('ij,jk,ik->i', pts, G, pts) % 4) == 0) & (((pts@Gbar) % 2) == 0).all(axis=1)
    P = pts[ok]; Pn = np.array([to_int(p) for p in P])
    par = (P@G@Fb.T) % 2                                     # (nP, nF): (c, p) odd
    mask = np.packbits(par.astype(np.uint8), axis=1); full = np.packbits(np.ones(len(Fb), dtype=np.uint8))
    allok = lambda m: (m == full).all(axis=-1)
    orth = ((P@G@P.T) % 2) == 0
    pos = {n: i for i, n in enumerate(Pn)}
    cnt = collections.Counter(); seen = set(); norb = collections.Counter()
    Cm = [np.array(g, dtype=np.int64) % 2 for g in Cgens]
    def span(U):
        out = set()
        for e in itertools.product((0, 1), repeat=len(U)):
            v = 0
            for a, u in zip(e, U):
                if a: v ^= int(u)
            if v: out.add(v)
        return frozenset(out)
    def new(U):
        S = span(U)
        if S in seen: return False
        fr = [S]; seen.add(S)
        while fr:
            nf = []
            for X in fr:
                Xa = np.array([from_int(v) for v in X])
                for g in Cm:
                    Y = frozenset(to_int(r) for r in (Xa@g) % 2)
                    if Y not in seen: seen.add(Y); nf.append(Y)
            fr = nf
        norb[len(U)] += 1
        return True
    for i in range(len(P)):
        if allok(mask[i]):
            cnt[1] += 1
            if new([Pn[i]]): yield [Pn[i]]
        J = np.nonzero(orth[i] & (Pn > Pn[i]))[0]
        for j in J:
            s = Pn[i] ^ Pn[j]
            if s < Pn[i] or s not in pos or s < Pn[j] and False: continue
            if not (Pn[j] < s): continue                       # canonical: p1 < p2 < p1^p2
            if rho < 2: break
            m2 = mask[i] | mask[j]
            if allok(m2):
                cnt[2] += 1
                if new([Pn[i], Pn[j]]): yield [Pn[i], Pn[j]]
            Kk = np.nonzero(orth[i] & orth[j] & (Pn > Pn[j]))[0]
            if rho < 3 or not len(Kk): continue
            p3 = Pn[Kk]
            c = (p3 < (p3 ^ Pn[i])) & (p3 < (p3 ^ Pn[j])) & (p3 < (p3 ^ s)) & (Pn[j] < p3)
            Kk = Kk[c]
            if not len(Kk): continue
            good = allok(m2[None, :] | mask[Kk])
            for k in Kk[good]:
                cnt[3] += 1
                if new([Pn[i], Pn[j], Pn[k]]): yield [Pn[i], Pn[j], Pn[k]]
    log(f'    subspaces passing pruning by dim: {dict(cnt)}; C-orbits {dict(norb)}')

V0 = None; CACHE = {}
def classify(T0):
    """(key, index) of the Aut(K)-class of the datum T0 among those seen so far (qfisom on [B0, (T0+1)B0])."""
    global V0
    if V0 is None: V0 = np.array(L_(pari('(G)->qfminim(G,4,,0)[3]')(M_(B0.tolist()))), dtype=np.int64).T
    A = (T0 + I)@B0
    key = tuple(sorted(collections.Counter(np.einsum('ij,jk,ik->i', V0, A, V0).tolist()).items()))
    lst = CACHE.setdefault(key, [])
    for j, (A1, res) in enumerate(lst):
        if pari('(a,b,c,d)->qfisom([a,b],[c,d])')(M_(B0.tolist()), M_(A1.tolist()), M_(B0.tolist()), M_(A.tolist())) != 0:
            return key, j, res
    return key, None, None
def dedupe_xdata(G, Ts, log):
    """Aut(X)-classes of the X-data (qfisom on [G, (T+1)G]); exact, so the reduced list is still complete."""
    V = np.array(L_(pari('(G)->qfminim(G,4,,0)[3]')(M_(G.tolist()))), dtype=np.int64).T
    buckets = collections.defaultdict(list); out = []
    for name, T in Ts:
        A = (T + I)@G
        key = tuple(sorted(collections.Counter(np.einsum('ij,jk,ik->i', V, A, V).tolist()).items()))
        if any(pari('(a,b,c,d)->qfisom([a,b],[c,d])')(M_(G.tolist()), M_(A1.tolist()), M_(G.tolist()), M_(A.tolist())) != 0
               for A1 in buckets[key]): continue
        buckets[key].append(A); out.append((name, T))
    log(f'  X-data deduplicated: {len(Ts)} -> {len(out)} Aut(X)-classes')
    return out
def run_class(xi, log, t=3, rmax=3, rho=3):
    outf = f'{HERE}/data_k0/exp8_X{xi}.json' if t == 3 else f'{HERE}/data_k0/exp8_t{t}_X{xi}.json'
    if os.path.exists(outf): log(f'class {xi}: {outf} exists, skipped'); return
    gen = json.load(open(f'{HERE}/data_k0/genus.json'))
    G = np.array(gen[xi]['gram'], dtype=np.int64)
    log(f'class {xi}: roots {gen[xi]["roots"]}, |Aut| {gen[xi]["aut"]}')
    ck = f'{HERE}/data_k0/partial_t{t}_X{xi}.json'
    if os.path.exists(ck):
        st = json.load(open(ck)); Ts = [(n, np.array(T, dtype=np.int64)) for n, T in st['Ts']]; recs = st['recs']; done = st['done']
        if not st.get('deduped'):
            Ts = Ts[:done] + dedupe_xdata(G, Ts[done:], log)
            json.dump(dict(Ts=[(n, T.tolist()) for n, T in Ts], recs=recs, done=done, deduped=True), open(ck, 'w'))
        log(f'  resumed from checkpoint: {done} of {len(Ts)} X-data done')
    else:
        Ts = dedupe_xdata(G, x_data(G, log, t, rmax), log); recs = []; done = 0
        json.dump(dict(Ts=[(n, T.tolist()) for n, T in Ts], recs=recs, done=0, deduped=True), open(ck, 'w'))
    log(f'  {len(Ts)} t={t} data of exponent <= 4 on X')
    GK0 = M_(B0.tolist())
    for di, (name, T) in enumerate(Ts):
        if di < done: continue
        Gbar = ((T + I)//2) % 2                               # 4E mod 2 (row convention)
        Fb = forbidden(G, T)
        ncand = 0; t0 = time.time()
        A = (T + I)@G; assert (A == A.T).all()
        CA = pari('(G,A)->qfauto([G,A])')(M_(G.tolist()), M_(A.tolist()))
        Cgens = [np.array(L_(g), dtype=np.int64).T for g in CA[1]]
        for g in Cgens: assert (g@G@g.T == G).all() and (g@T == T@g).all()
        log(f'  datum {name}: |C| = {CA[0]}')
        for U in subspaces(G, Gbar, Fb, log, Cgens, rho):
            Ub = [from_int(n) for n in U]
            ke.B = G
            for bits, Wp in ke.lifts(Ub):
                ncand += 1
                K2 = hnf_rows(ke.kprime2(np.array(Ub), Wp)); G2 = K2@G@K2.T
                if (G2 % 4).any(): continue
                GK = G2//4
                if int(pari('(G)->qfminim(G,2,,0)[1]')(M_(GK.tolist()))) > 0: continue
                phi = pari.qfisom(M_(GK.tolist()), GK0)
                if phi == 0: continue
                # T on K~ (rows = K~ basis in X coords = K2/2): T_K = Kb T Kb^-1
                Kb = K2.astype(object); TK2 = np.array(L_(M_((Kb@T).tolist()) * M_(Kb.tolist())**-1), dtype=object)
                if any(x != int(x) for x in TK2.flat): continue
                TK = TK2.astype(np.int64)
                # transport to gram.json coords: phi (pari, column) satisfies phi~ * GK0 * phi = GK  -> row map P = phi~
                P = np.array(L_(phi), dtype=np.int64).T
                assert (P@B0@P.T == GK).all()
                Pi = np.round(np.linalg.inv(P.astype(float))).astype(np.int64); assert (Pi@P == I).all()
                T0 = Pi@TK@P
                assert (T0@B0 == B0@T0.T).all()
                q = qmin(M(T0.tolist()))
                rec = dict(X=xi, xdatum=name, U=[int(u) for u in U], lift=list(bits), q=q, T=T0.tolist(),
                           exp8=bool(((T0+I) % 2 != 0).any()))
                if q is not None and q >= 8:
                    key, j, res = classify(T0)
                    if j is None:
                        v7, mp, md = stage1.verdict(I, T0); res = dict(primal_le14=mp, dual_le14=md, survives=(mp == 0 and md == 0))
                        CACHE[key].append((((T0 + I)@B0), res)); res = dict(res, new_class=True)
                    rec.update(res)
                if q is None or q < 8 or not rec.get('new_class'): rec.pop('T')
                recs.append(rec)
                if rec.get('new_class') or rec.get('survives'): log(f'    K~ ≅ K: {name} U={U} lift={bits} q={q} exp8={rec["exp8"]} verdict={rec.get("primal_le14")},{rec.get("dual_le14")}')
        log(f'  datum {name}: {len(Fb)} forbidden classes, {ncand} candidates ({time.time()-t0:.0f}s)')
        st = dict(Ts=[(n, TT.tolist()) for n, TT in Ts], recs=recs, done=di + 1, deduped=True)
        json.dump(st, open(ck + '.tmp', 'w')); os.replace(ck + '.tmp', ck)
    json.dump(dict(X=xi, n_xdata=len(Ts), records=recs), open(outf, 'w')); os.remove(ck)
    c = collections.Counter((r['q'] is not None and r['q'] >= 8, r.get('survives'), bool(r.get('new_class'))) for r in recs)
    log(f'summary class {xi}: {len(recs)} K~ ≅ K; (q>=8, survives, new class): {dict(c)}; classes so far {sum(len(v) for v in CACHE.values())}')

if __name__ == '__main__':
    stage1.watchdog(9000)
    log = lambda s: print(s, flush=True)
    opts = dict(a[2:].split('=') for a in sys.argv[1:] if a.startswith('--'))
    t = int(opts.get('t', 3)); rmax = int(opts.get('rmax', min(t, 12 - t, 3))); rho = int(opts.get('rho', min(t, 12 - t, 3)))
    log(f't = {t}, X-side r <= {rmax}, rho <= {rho}')
    for xi in [int(a) for a in sys.argv[1:] if not a.startswith('--')]: run_class(xi, log, t, rmax, rho)
