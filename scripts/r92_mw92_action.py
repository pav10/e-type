#!/usr/bin/env python3
"""Recover the action of U_2(47) (hence PSU_2(47) = PSL_2(47), PGU_2(47) = PGL_2(47)) and of mu_6 on MW92.

MW92 = Mordell-Weil lattice of E: y^2 = x^3 + t^48 + s^48 over F_{47^2}(t) (scripts/r92lit_mw92_build.py).
B in U_2(F_{47^2}) (B B^* = 1) acts by the substitution (t, s) -> B (t, s), which preserves t^48 + s^48 = t^(q+1) + s^(q+1);
a polynomial section with forms (l1, l2) = rows of A goes to the section with forms rows of A B.
c in mu_6 acts by (x, y) -> (c^2 x, c^3 y)  (the Z[omega]-structure).
We rebuild the 200 sections of the build script (same seed), its basis of the lattice, and compute the matrices of
the generators on that basis from the height pairing.  Output (cache, scratch): mw92_action.json with
  G (Gram matrix of the basis), gens (SU_2 generators), gdet (an element with det of order 48), omega (order 3 map),
all as integer matrices acting on coordinate COLUMNS: g . e_j = sum_i M[i][j] e_i,  M^T G M = G.
"""
import sys, os, json, random, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r92lit_mw92_build as mw
import cypari2
SCR = os.environ.get("R92_SCRATCH", "/tmp/claude-0/s/163932664219/scratchpad/agentJ")
P, Q2 = mw.P, mw.Q2
fmul, fadd, fsub, fneg, conj, norm, fpow = mw.fmul, mw.fadd, mw.fsub, mw.fneg, mw.conj, mw.norm, mw.fpow

def pairing(p1, p2):
    if p1 == p2: return 16
    X = [fsub(u, v) for u, v in zip(p1[0], p2[0])]
    Y = [fsub(u, v) for u, v in zip(p1[1], p2[1])]
    return 8 - mw.common_degree(X, Y)

def section(A, lam, eps):
    (a, b), (c, d) = A
    return (tuple(mw.scal(lam, mw.linpow(a, b, 16))), tuple(mw.scal(eps, mw.linpow(c, d, 24))))

def matmul2(A, B):
    return tuple(tuple(fadd(fmul(A[i][0], B[0][j]), fmul(A[i][1], B[1][j])) for j in range(2)) for i in range(2))

def setup():
    t0 = time.time()
    rng = random.Random(0); NP = 200
    cube_m1 = [u for u in range(1, Q2) if fpow(u, 3) == fneg(1)]
    data = []; seen = set()
    while len(data) < NP:
        A = mw.unitary_random(rng)
        lam = rng.choice(cube_m1); eps = rng.choice([1, fneg(1)])
        s = section(A, lam, eps)
        if s in seen: continue
        seen.add(s); data.append((A, lam, eps, s))
    pts = [d[3] for d in data]
    G = [[pairing(pts[i], pts[j]) for j in range(NP)] for i in range(NP)]
    print("pairings (%.0fs)" % (time.time() - t0), flush=True)
    pari = cypari2.Pari(); pari.allocatemem(2 * 10 ** 9)
    pari("GG = %s" % ("[" + ";".join(",".join(str(v) for v in row) for row in G) + "]"))
    pari("ix = matindexrank(GG)[1]; GB = vecextract(GG, ix, ix); C = GB^-1 * vecextract(GG, ix, vector(#GG, i, i))")
    pari("Dn = denominator(C); H = mathnf(Dn * C) / Dn; H = H[, #H - 92 + 1 .. #H]")
    pari("Gm = mattranspose(H) * GB * H; U = qflllgram(Gm, 1); Gm = mattranspose(U) * Gm * U; HU = H * U")
    ix = [int(i) - 1 for i in pari("ix")]
    assert len(ix) == 92
    # reference check against the stored Gram matrix
    ref = json.load(open(os.path.join(mw.ROOT, "results", "r92lit_mw92_gram.json")))
    assert str(pari("Gm")).replace(" ", "") == ref["G"].replace(" ", ""), "basis differs from results/r92lit_mw92_gram.json"
    ctx = dict(pari=pari, data=data, pts=pts, ix=ix, rng=rng, t0=t0)
    return ctx

def matrix_of(ctx, img):
    pari, pts, ix = ctx["pari"], ctx["pts"], ctx["ix"]
    if True:           # img: list of 92 sections = images of pts[ix]
        Pm = [[pairing(img[i], pts[ix[k]]) for i in range(92)] for k in range(92)]   # Pm[k][i] = <g P_i, P_k>
        pari("Pm = %s" % ("[" + ";".join(",".join(map(str, r)) for r in Pm) + "]"))
        pari("X = GB^-1 * Pm; M = HU^-1 * X * HU")
        assert pari("denominator(M) == 1"), "non-integral action"
        assert pari("M~ * Gm * M == Gm"), "action does not preserve the form"
        return [[int(c) for c in r] for r in pari("Vec(M~)")]   # rows of M
def image_of_B(ctx, B):
    data, ix = ctx["data"], ctx["ix"]
    return [section(matmul2(data[i][0], B), data[i][1], data[i][2]) for i in ix]

def main():
    ctx = setup(); pari, data, pts, ix, rng, t0 = [ctx[k] for k in ("pari", "data", "pts", "ix", "rng", "t0")]
    matrix_of_ = lambda img: matrix_of(ctx, img)
    def rand_su(e1=True):
        while True:
            A = mw.unitary_random(rng)
            d = fsub(fmul(A[0][0], A[1][1]), fmul(A[0][1], A[1][0]))
            if (d == 1) == e1: return A, d
    if len(sys.argv) > 1 and sys.argv[1] == "traces": return traces(ctx)
    out = {"G": [[int(c) for c in r] for r in pari("Vec(Gm~)")]}
    gens = []
    for k in range(2):
        B, _ = rand_su(True)
        img = [section(matmul2(data[i][0], B), data[i][1], data[i][2]) for i in ix]
        out.setdefault("Bgens", []).append([list(r) for r in B])
        gens.append(matrix_of_(img)); print("SU generator %d done (%.0fs)" % (k, time.time() - t0), flush=True)
    out["gens"] = gens
    # an element of U_2 with det a generator of the norm-one group (order 48)
    while True:
        B, d = rand_su(False)
        k = 1; w = d
        while w != 1: w = fmul(w, d); k += 1
        if k == 48: break
    img = [section(matmul2(data[i][0], B), data[i][1], data[i][2]) for i in ix]
    out["gdet"] = matrix_of_(img); out["Bgdet"] = [list(r) for r in B]
    # check that the two SU_2 matrices generate SU_2(47) = SL_2(47) (order 103776) by closure
    els = {((1, 0), (0, 1))}; frontier = [((1, 0), (0, 1))]
    Bs = [tuple(tuple(r) for r in X) for X in out["Bgens"]]
    while frontier:
        nf = []
        for X in frontier:
            for Y in Bs:
                Z = matmul2(X, Y)
                if Z not in els: els.add(Z); nf.append(Z)
        frontier = nf
    print("order of <B1, B2> in SU_2(F_47^2):", len(els), flush=True)
    assert len(els) == 47 * (47 ** 2 - 1)
    out["SU_order_checked"] = len(els)
    # omega: x -> w x with w a primitive cube root of unity (c^2 for c of order 6; on y: c^3 = -1 if c of order 6; use c of order 3)
    w3 = [u for u in range(2, Q2) if fpow(u, 3) == 1 and u != 1][0]
    img = [(tuple(fmul(w3, v) for v in pts[i][0]), pts[i][1]) for i in ix]
    out["omega"] = matrix_of_(img)
    json.dump(out, open(SCR + "/mw92_action.json", "w"))
    print("written %s/mw92_action.json (%.0fs)" % (SCR, time.time() - t0))

def traces(ctx):
    """traces of diag(u^k, u^-k), u of order 48 (elliptic torus of SU_2 = SL_2(47)), of a unipotent and of a split element"""
    u = mw.EXP[(Q2 - 1) // 48]
    for k in (1, 2, 3, 4, 6, 8, 12, 16, 24):
        B = ((fpow(u, k), 0), (0, fpow(u, 48 - k)))
        M = matrix_of(ctx, image_of_B(ctx, B))
        print("elliptic u^%d (order %d in SL2):  trace %d" % (k, 48 // __import__("math").gcd(48, k), sum(M[i][i] for i in range(92))), flush=True)
    # elements of SU_2 of order 47 / 23: search random elements and use their characteristic order
    rng = random.Random(5); done = set()
    while len(done) < 2:
        B = None
        while True:
            A = mw.unitary_random(rng)
            if fsub(fmul(A[0][0], A[1][1]), fmul(A[0][1], A[1][0])) == 1: break
        tr = fadd(A[0][0], A[1][1])
        typ = "unipotent" if tr == 2 or tr == fneg(2) else ("split" if mw.fpow(fsub(fmul(tr, tr), 4), (P - 1) // 2 * (P + 1)) == 1 and fpow(tr, P) == tr and fpow(fsub(fmul(tr, tr), 4), (P - 1) // 2) == 1 else None)
        if typ is None or typ in done or A == ((1, 0), (0, 1)) or A == ((fneg(1), 0), (0, fneg(1))): continue
        done.add(typ)
        M = matrix_of(ctx, image_of_B(ctx, A))
        print("%s element (trace %d in F_q2):  trace %d" % (typ, tr, sum(M[i][i] for i in range(92))), flush=True)

if __name__ == "__main__":
    main()
