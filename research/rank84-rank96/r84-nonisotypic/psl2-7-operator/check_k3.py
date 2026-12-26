"""Independent checks for k = 3 (class 3 in classes.json is k=5; k=3 is index 6):
 (1) enumerate T_R by a direct search over vectors of R (no Lagrangian parametrisation) and compare with enum_TR;
 (2) for t = 0 and t = 6 (T_N = -1 resp. 7 on N) test integrality of T_N + T_R on K by explicit matrix products."""
import numpy as np, collections, time
import operator_search as o
from operator_search import pari, M, L, lll_basis, YS, gram, Bm, short
CI = 6
y = M(YS[CI]['y']); I = pari.matid(12)
N = lll_basis(pari.matkerint((y-I).mattranspose()).mattranspose())
R = lll_basis(pari.matkerint((I+y+y*y).mattranspose()).mattranspose())
m = int(pari.matsize(R)[0]); k = m//2; nN = 12-m
yR = pari.matsolve(R.mattranspose(), (R*y).mattranspose()).mattranspose()
G = np.array(L(gram(R, Bm)), dtype=np.int64); ynp = np.array(L(yR), dtype=np.int64); y2 = ynp@ynp
t0 = time.time()
TR, nsub, nsurv, minR = o.enum_TR(R, yR)
print('Lagrangian method:', len(TR), 'operators', f'({time.time()-t0:.0f}s)')
# direct: Z[w]-basis f_1..f_k, images s_i any vectors of R with |s_i|^2 = 7|f_i|^2
sv = [np.array(w, dtype=np.int64) for w in short(gram(R, Bm), minR+2)]
rng = np.random.default_rng(1)
while True:
    F = np.array([sv[i] for i in rng.choice(len(sv), k, replace=False)])
    if abs(round(np.linalg.det(np.vstack([F, F@ynp]).astype(float)))) == 1: break
fn = [int(f@G@f) for f in F]
allv = collections.defaultdict(list)
for w in short(gram(R, Bm), 7*max(fn)):
    w = np.array(w, dtype=np.int64)
    for s in (w, -w): allv[int(s@G@s)].append(s)
CA = {n: np.array(v) for n, v in allv.items()}
sols = []
def rec(ch):
    i = len(ch)
    if i == k:
        Ss = np.array(ch); Z = np.vstack([F, F@ynp])
        Tm = np.array(L(M(Z.tolist())**-1*M(np.vstack([Ss, Ss@y2]).tolist())), dtype=object)
        if any(x.denominator != 1 if hasattr(x, 'denominator') else False for x in Tm.flat): return
        Tm = Tm.astype(np.int64)
        if (Tm@G == G@Tm.T).all() and (Tm@Tm == 7*np.eye(m, dtype=np.int64)).all() and (ynp@Tm == Tm@y2).all(): sols.append(Tm)
        return
    fi = F[i]; c = CA[7*fn[i]]; cG = c@G
    mask = (cG@(fi@ynp) == (c@y2)@G@fi) & (np.einsum('ij,ij->i', cG, c@y2) == 7*(fi@G@(fi@ynp)))
    for j in range(i):
        sj, fj = ch[j], F[j]
        mask &= (cG@sj == 7*(fi@G@fj)) & (cG@(sj@y2) == 7*(fi@G@(fj@ynp)))
        mask &= (cG@fj == fi@G@sj) & (cG@(fj@ynp) == fi@G@(sj@y2))
    for s in c[mask]: rec(ch+[s])
rec([])
A = {tuple(T.flatten()) for T in TR}; B_ = {tuple(T.flatten()) for T in sols}
print('direct method:', len(sols), 'operators; same set:', A == B_, f'({time.time()-t0:.0f}s)')
C = pari.matconcat([N.mattranspose(), R.mattranspose()]).mattranspose(); Ci = C**-1
for eps, t in ((-1, 0), (7, 6)):
    ok = 0
    for Bt in sols:
        D = np.zeros((12, 12), dtype=np.int64); D[:nN, :nN] = eps*np.eye(nN, dtype=np.int64); D[nN:, nN:] = Bt
        if pari.denominator(Ci*M(D.tolist())*C) == 1: ok += 1
    print(f't={t}: T_N = {eps}: integral glued operators {ok} of {len(sols)}')
# (3) all t, independent of the glue-residue code: T = Ci D C is integral iff
#     3*Ci[:, :nN] T_N C[:nN] + 3*Ci[:, nN:] T_R C[nN:]  == 0 (mod 3) entrywise.
TN = o.enum_TN(N)
Cn = np.array(L(C), dtype=np.int64); Ci3 = np.array(L(3*Ci), dtype=np.int64)
def key(P): return (P % 3).tobytes()
kr = collections.Counter(key(Ci3[:, nN:]@Bt@Cn[nN:]) for Bt in sols)
cnt = collections.Counter()
for t, A in TN:
    cnt[t] += kr.get(key(-(Ci3[:, :nN]@A@Cn[:nN])), 0)
print('integral glued operators per t (no q condition):', dict(sorted(cnt.items())))
# (4) t = 4: every T_N that glues with some T_R has an explicit n in N, n not in V1, with q(n) < 8.
GN = np.array(L(gram(N, Bm)), dtype=np.int64)
SV = []
for w in short(gram(N, Bm), 16):
    w = np.array(w, dtype=np.int64); SV.append(w)
SV = np.array(SV)
glue4 = [A for t, A in TN if t == 4 and kr.get(key(-(Ci3[:, :nN]@A@Cn[:nN])), 0)]
bad = 0; worst = 0
for A in glue4:
    Q = (7*np.eye(nN, dtype=np.int64) - A)@GN
    q = np.einsum('ij,jk,ik->i', SV, Q, SV)
    w = q[(q > 0)]
    if not (w < 8).any(): bad += 1
    else: worst = max(worst, int(w.min()))
print(f't=4: {len(glue4)} gluing T_N; witnesses with 0 < q < 8 among vectors of norm <= 16 found for all but {bad}; largest witness q = {worst}')
