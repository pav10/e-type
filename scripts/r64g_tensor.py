#!/usr/bin/env python3
"""r64g: rank-64 lattices of the central product SL2(5) o SL2(17) in the tensor modules
   a = 2 (x) 8   (End F = Q(sqrt5, sqrt17)),  b = 2 (x) 16 (End Q(sqrt5)),  c = 4 (x) 8 (End Q(sqrt17)),  d = 4 (x) 16 (End Q).
No permutation module of the group contains these with odd multiplicity (an order-17 element is fixed-point-free, and
without it the Galois conjugates have equal restrictions), so they are built from the base lattices of gap/r64g_base.g:
W1 (SL2(17), rank 32, End D1 quaternion over Z1) and W2 (SL2(5), rank 8, End D2 over Z2).  If D1 = B (x) Z1 and
D2 = B (x) Z2 for one quaternion algebra B = (-a, -b)_Q, pick i_k, j_k in D_k with i^2 = -a, j^2 = -b, ij = -ji; then
  W' = ker(i1 (x) 1 - 1 (x) i2)  ∩  ker(j1 (x) j2 - b)        (dimension 32*8/4 = 64)
is a G-submodule of W1 (x) W2 (End(W1 (x) W2) = D1 (x) D2 = M4(Z1 Z2), and W' is the image of a primitive idempotent).
Output: agentR/lat/T_<tag>.json: gram (integral, primitive), gens (column action), Z (generator of the centre of End or 0).
usage: r64g_tensor.py tag     (tag in a b c d)"""
import sys, os, json, itertools, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.environ.setdefault("R92_SCRATCH", "/tmp/claude-0/s/163932664219/scratchpad/agentR")
import r92_common as C
pari = C.pari
LAT = "/tmp/claude-0/s/163932664219/scratchpad/agentR/lat/"
tag = sys.argv[1]
f1, f2 = {"a": ("base17_8", "base5_2"), "b": ("base17_16", "base5_2"), "c": ("base17_8", "base5_4"), "d": ("base17_16", "base5_4"),
    "g": ("base17_16", "base6_4a"), "h": ("base17_16", "base6_4b"), "i": ("base17_8", "base6_4a"), "j": ("base17_8", "base6_4b")}[tag]

def load(nm):
    D = json.loads(open(LAT + nm + ".json").read().replace("\\\n", "").replace("\n", ""))
    T = lambda M: [list(r) for r in zip(*M)]
    return D["gram"], [T(g) for g in D["gens"]], D["rank"]

def module(nm, pre):
    G, gens, n = load(nm)
    C.setup_gens(gens)
    k = C.commutant(len(gens), n)
    pari("%sG = %s; %sg = g_; %sD = Dq; %sn = %d" % (pre, C.gp(G), pre, pre, pre, n))
    for g in gens: pass
    assert pari("vecmin(vector(#%sg, s, %sg[s]~ * %sG * %sg[s] == %sG))" % ((pre,) * 5))
    # skew-adjoint part (x* = G^-1 x~ G)
    pari("%sadj(x) = %sG^-1 * x~ * %sG" % (pre, pre, pre))
    pari("SK = matker(matconcat(vector(#%sD, j, concat(Vec(%sadj(%sD[j]) + %sD[j])))))" % ((pre,) * 4))
    pari("%sS = vector(#SK, j, my(X = sum(i = 1, #%sD, SK[i, j] * %sD[i])); X / content(X))" % ((pre,) * 3))
    # positive form tr(x x*) on the skew part
    pari("%sQ = matrix(#%sS, #%sS, a, c, trace(%sS[a] * %sadj(%sS[c])))" % ((pre,) * 6))
    print(nm, ": rank", n, " dim End =", k, " skew part dim", int(pari("#%sS" % pre)), flush=True)
    return n

def pure_norms(pre, cons=None, bound=None, maxn=4000):
    """skew elements x (integral comb. of the basis pre S, optionally in the subspace cons) with x^2 = -c (c rational scalar).
    Returns list of (c, x as GP expression index)."""
    if cons is None: pari("WSP = %sS" % pre)
    else: pari("WSP = %s" % cons)
    pari("QQ = matrix(#WSP, #WSP, a, c, trace(WSP[a] * %sadj(WSP[c])))" % pre)
    pari("QQ = QQ / content(QQ)")
    nb = int(pari("#WSP"))
    # increase radius until enough
    r = int(pari("vecmin(vector(#WSP, i, QQ[i, i]))"))
    out = []
    for mult in (1, 2, 4, 8, 16, 32):
        pari("V = qfminim(QQ, %d, %d, 2)[3]" % (r * mult, maxn))
        nv = int(pari("#V"))
        for t in range(nv):
            pari("X = sum(i = 1, #WSP, V[i, %d] * WSP[i]); X2 = X * X" % (t + 1))
            if pari("X2 == X2[1,1] * matid(#X2)"):
                c = -pari("X2[1,1]")
                out.append((c, t + 1))
                pari("PX%d = X" % len(out))
        if len(out) >= 10: break
    return out

n1 = module(f1, "A"); n2 = module(f2, "B")
def sqfree(c):
    c = pari(c); num = pari("core(numerator(%s) * denominator(%s))" % (c, c)); return int(num)
nA = pure_norms("A"); nB = pure_norms("B")
print("module 1 pure norms (squarefree class):", sorted({sqfree(c) for c, _ in nA}))
print("module 2 pure norms (squarefree class):", sorted({sqfree(c) for c, _ in nB}))
# store candidate elements
def elems(pre, lst):
    res = []
    for c, t in lst: pass
    return res
pari("PA = List(); PB = List()")
for c, t in nA:
    pari("X = sum(i = 1, #AS, V0[i] * AS[i])") if False else None
# recompute: elements with given squarefree class
def find(pre, a, cons=None):
    lst = pure_norms(pre, cons)
    for c, t in lst:
        if sqfree(c) == a:
            pari("X = sum(i = 1, #WSP, V[i, %d] * WSP[i])" % t) if False else None
    return lst
common = sorted({sqfree(c) for c, _ in nA} & {sqfree(c) for c, _ in nB})
print("common classes a:", common, flush=True)
assert common
def pick(pre, a, cons=None):
    """returns (GP name of an element x with x^2 = -a*s^2, s) normalised to x/s so that x^2 = -a"""
    if cons is None: pari("WSP = %sS" % pre)
    else: pari("WSP = %s" % cons)
    pari("QQ = matrix(#WSP, #WSP, u, v, trace(WSP[u] * %sadj(WSP[v]))); QQ = QQ / content(QQ)" % pre)
    r = int(pari("vecmin(vector(#WSP, i, QQ[i, i]))"))
    for mult in (1, 2, 4, 8, 16, 32, 64, 128):
        pari("V = qfminim(QQ, %d, 20000, 2)[3]" % (r * mult))
        for t in range(int(pari("#V"))):
            pari("X = sum(i = 1, #WSP, V[i, %d] * WSP[i]); X2 = X * X" % (t + 1))
            if pari("X2 == X2[1,1] * matid(#X2)"):
                c = -pari("X2[1,1]")
                if c > 0 and pari("issquare(%s / %d)" % (c, a)):
                    s = pari("sqrtint(numerator(%s/%d))/sqrtint(denominator(%s/%d))" % (c, a, c, a)) if pari("type(%s/%d) != \"t_INT\"" % (c, a)) else pari("sqrtint(%s/%d)" % (c, a))
                    return pari("X / %s" % s)
    return None
done = False
for a in common:
    iA = pick("A", a); iB = pick("B", a)
    if iA is None or iB is None: continue
    pari("iA = %s; iB = %s" % (iA, iB))
    assert pari("iA^2 == -%d * matid(#iA) && iB^2 == -%d * matid(#iB)" % (a, a))
    # anticommuting skew elements
    for pre, nm in (("A", "iA"), ("B", "iB")):
        pari("K = matker(matconcat(vector(#%sS, j, concat(Vec(%s * %sS[j] + %sS[j] * %s)))))" % (pre, nm, pre, pre, nm))
        pari("%sJ = vector(#K, j, my(X = sum(i = 1, #%sS, K[i, j] * %sS[i])); X / content(X))" % (pre, pre, pre))
    lA = pure_norms("A", "AJ"); lB = pure_norms("B", "BJ")
    cb = sorted({sqfree(c) for c, _ in lA} & {sqfree(c) for c, _ in lB})
    print("a =", a, ": common classes b:", cb, flush=True)
    for b in cb:
        jA = pick("A", b, "AJ"); jB = pick("B", b, "BJ")
        if jA is None or jB is None: continue
        pari("jA = %s; jB = %s" % (jA, jB))
        assert pari("jA * iA == -iA * jA && jB * iB == -iB * jB && jA^2 == -%d*matid(#jA) && jB^2 == -%d*matid(#jB)" % (b, b))
        done = True; break
    if done: break
assert done, "no common quaternion basis found"
print("B = (-%d, -%d)" % (a, b), flush=True)
N = n1 * n2
pari("kr(X, Y) = my(a = matsize(X)[1], c = matsize(Y)[1]); matrix(a*c, a*c, u, v, X[(u-1)\\c+1, (v-1)\\c+1] * Y[(u-1)%c+1, (v-1)%c+1])")
pari("z1 = kr(iA, matid(%d)) - kr(matid(%d), iB); z2 = kr(jA, jB) - %d * matid(%d)" % (n2, n1, b, N))
pari("KW = matker(matconcat([z1; z2]))")
dimW = int(pari("#KW")); print("dim W' =", dimW, flush=True); assert dimW == 64
pari("KW = matrixqz(KW * denominator(KW), -2)")     # W' ∩ Z^N  (Z-basis)
pari("GT = kr(AG, BG); GW = KW~ * GT * KW")
gens = []
pari("gl = concat(vector(#Ag, s, kr(Ag[s], matid(%d))), vector(#Bg, s, kr(matid(%d), Bg[s])))" % (n2, n1))
pari("GG = vector(#gl, s, matinverseimage(KW, gl[s] * KW))")
assert pari("vecmin(vector(#GG, s, denominator(GG[s]) == 1 && GG[s]~ * GW * GG[s] == GW))")
pari("cG = content(GW); GW = GW / cG; U = qflllgram(GW, 1); GW = U~ * GW * U; GG = vector(#GG, s, U^-1 * GG[s] * U)")
# centre: from the centres of D1, D2 (central elements of the commutants)
Zs = []
for pre, nn, left in (("A", n1, True), ("B", n2, False)):
    pari("CZ = matker(matconcat(vector(#%sD, j, concat(vector(#%sD, k, concat(Vec(%sD[j] * %sD[k] - %sD[k] * %sD[j])))))))" % ((pre,) * 6))
    pari("ZZ = vector(#CZ, j, my(X = sum(i = 1, #%sD, CZ[i, j] * %sD[i])); X / content(X))" % (pre, pre))
    for t in range(int(pari("#ZZ"))):
        if pari("ZZ[%d] != ZZ[%d][1,1] * matid(#ZZ[%d])" % ((t + 1,) * 3)):
            pari("Zb = %s" % ("kr(ZZ[%d], matid(%d))" % (t + 1, n2) if left else "kr(matid(%d), ZZ[%d])" % (n1, t + 1)))
            pari("Zw = U^-1 * matinverseimage(KW, Zb * KW) * U")
            Zs.append(C.getmatq("Zw"))
print("centre generators:", len(Zs), " det GW =", pari("factor(matdet(GW))"), " even:", bool(pari("vecmin(vector(#GW,i,GW[i,i]%2==0))")), flush=True)
out = {"tag": tag, "rank": 64, "B": [a, b], "gram": C.getmat("GW"), "gens": [C.getmat("GG[%d]" % (s + 1)) for s in range(int(pari("#GG")))], "Z": Zs}
json.dump(out, open(LAT + "T_%s.json" % tag, "w"))
print("written", LAT + "T_%s.json" % tag)
