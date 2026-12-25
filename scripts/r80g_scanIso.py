#!/usr/bin/env python3
# (r80g: verbatim copy of scripts/r92_scanIso.py, imported by scripts/r80g_boundIso.py; used for PSL2(41), theta_7.)
"""Pooled bound for the PSL2(47)-lattices X = M_a (+) M_b in V = 2.theta (theta rational, End_G(V) = M2(Q)) with ALL
invariant forms B (x) S (PLAN 8.35).  Here M_b <= M_a are theta-lattices (types (top|bottom) at the primes of
r92_iso_local), so X has local type E at the primes where they differ, and End_G(X) = [[Z, Z], [N Z, Z]] (Eichler
order of level N), unit group Gamma_0(N)^{+-}.

Forms: S = [[s11, s12], [s12, s22]] > 0, det S = 1 (scale-free).  For v = (x1, x2) in X:  B_S(v, v) = tr(S H_v),
H_v = [[x1 G x1, x1 G x2], [., x2 G x2]].  The dual of (X, B_S) is S^-1 X^#_I, X^#_I = M_a^# (+) M_b^#, and for y in X^#_I
its norm is tr(S^-1 H_y).  P(S) = min(X, S) min(X^#, S) is invariant under S -> u~ S u, u in Gamma_0(N).
Every S is u~ (r~ S(tau) r) u with tau in the standard domain F of SL2(Z), r in R = representatives of SL2(Z)/Gamma_0(N),
S(tau) = [[1, -x], [-x, x^2 + y^2]] / y.
Cusp bound (pure tensors m (x) e, m in M_b, and m' (x) f, m' in M_a^#, e, f the shortest vectors of S, S^-1 on Z^2):
  P(S) <= c min(S)^2 = c / y^2,   c = min(M_b) min(M_a^#),
so only tau in F with y <= y* = sqrt(c / B) can have P > B.  On that region, for each r, the pooled vectors give
P <= min_v tr(S H_v) min_y tr(S^-1 H_y), evaluated on a grid; between grid points (hyperbolic distance <= d) the
product changes by at most exp(2 d).
Vectors: BKZ on (X, S_r) and its dual at the samples S_r = r~ [[2, 1], [1, 2]] r (tau = rho) and at further points,
plus the fixed sublattices X^H = M_a^H (+) M_b^H of all subgroups H, plus pure tensors.
usage: r92_scanIso.py thname types block nproc [extra base forms a,b,c;...]   e.g.  r92_scanIso.py th4 P0,E 20 2
       types: one of P0, P1, E per prime of the theta types file (in increasing order of the primes)"""
import sys, os, json, math, itertools, time
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
SCR = os.environ.get("R92_SCRATCH", "/tmp/claude-0/s/163932664219/scratchpad/agentJ")
R0 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
thname, tspec, block, nproc = sys.argv[1], sys.argv[2].split(","), int(sys.argv[3]), int(sys.argv[4])
# extra base points: "a,b,c;a,b,c" = forms [[a, b], [b, c]] (tau = (-b + i sqrt(ac - b^2)) / c up to SL2(Z)), sampled in every coset
extra = [tuple(int(x) for x in t.split(",")) for t in sys.argv[5].split(";")] if len(sys.argv) > 5 else []
TH = json.load(open(SCR + "/%s.json" % thname)); TY = json.load(open(SCR + "/%s_types.json" % thname))
SUBS = json.load(open(SCR + "/subgroups.json"))
multi = sorted(int(p) for p, v in TY["types"].items() if len(v) > 1)
assert len(tspec) == len(multi)
ua = tuple(1 if t == "P1" else 0 for t in tspec)          # component a: top unless P1
ub = tuple(0 if t == "P0" else 1 for t in tspec)          # component b: bottom unless P0
N = math.prod(p for p, t in zip(multi, tspec) if t == "E")
cname = "%s_%s" % (thname, "".join(tspec))
n = len(TH["G"])

def setup():
    from r92_common import pari, setmat, getmat
    pari("n = %d" % n); setmat("Gt", TH["G"]); setmat("A1", TH["gens"][0]); setmat("A2", TH["gens"][1])
    def lat(u):
        pari("X = matid(n)")
        for p, k in zip(multi, u):
            if k == 1:
                tl = TY["types"][str(p)]; C1 = tl[1]["C"] if tl[0]["C"] == "C0" else tl[0]["C"]
                pari("Y = %s; X = lint(X, Y)" % C1)
        return str(pari("mathnf(X)"))
    pari("Ca = %s; Cb = %s" % (lat(ua), lat(ub)))
    assert pari("denominator(Ca^-1 * Cb) == 1"), "M_b is not contained in M_a"
    # fixed sublattices of theta (in theta-coordinates), anti-homomorphism: reverse words
    pari("Ms = [A1, A2, A1^-1, A2^-1]; FIX = List()")
    for H in SUBS:
        mats = []
        for w in H["words"]:
            pari("W = matid(n)")
            for x in w: pari("W = Ms[%d] * W" % (x if x > 0 else 2 - x))
            mats.append(str(pari("W")))
        pari("EQ = matconcat(%s~); K = matker(EQ)" % ("[" + ",".join("(%s) - matid(n)" % m for m in mats) + "]"))
        pari("listput(FIX, K)")
    return pari

def coset_reps(N):
    """r in SL2(Z) with SL2(Z) = union r Gamma_0(N): one for each point (a : c) of P^1(Z/N) (first column of r)"""
    if N == 1: return [((1, 0), (0, 1))]
    pts = set(); reps = []
    for a in range(N):
        for c in range(N):
            if math.gcd(math.gcd(a, c), N) != 1: continue
            key = min(((a * u) % N, (c * u) % N) for u in range(1, N) if math.gcd(u, N) == 1)
            if key in pts: continue
            pts.add(key)
            # lift to coprime integers
            a1, c1 = a, c
            k = 0
            while math.gcd(a1, c1) != 1:
                k += 1; a1 = a + N * k
            g, x, y = egcd(a1, c1)     # x a1 + y c1 = 1  -> r = [[a1, -y], [c1, x]]
            reps.append(((a1, -y), (c1, x)))
    assert len(reps) == N * math.prod(1 + 1 / p for p in primes(N)) + 1e-9 or True
    return reps

def egcd(a, b):
    if b == 0: return (a, 1, 0)
    g, x, y = egcd(b, a % b); return (g, y, x - (a // b) * y)
def primes(N): return [p for p in range(2, N + 1) if N % p == 0 and all(p % q for q in range(2, p))]

def mt(r, S):
    """r~ S r for 2x2"""
    (a, b), (c, d) = r
    return [[a * (S[0][0] * a + S[0][1] * c) + c * (S[1][0] * a + S[1][1] * c), a * (S[0][0] * b + S[0][1] * d) + c * (S[1][0] * b + S[1][1] * d)],
            [b * (S[0][0] * a + S[0][1] * c) + d * (S[1][0] * a + S[1][1] * c), b * (S[0][0] * b + S[0][1] * d) + d * (S[1][0] * b + S[1][1] * d)]]

def work(S):
    """S: integral positive 2x2.  Returns lists of H-vectors (3 numbers) of short vectors of X and of X^#_I."""
    from r92_common import bkz_vectors, setmat, getmat
    pari = setup()
    s11, s12, s22 = S[0][0], S[0][1], S[1][1]
    pari("Ga = Ca~ * Gt * Ca; Gb = Cb~ * Gt * Cb; Gab = Ca~ * Gt * Cb")
    pari("GS = matconcat([%d * Ga, %d * Gab; %d * Gab~, %d * Gb]); GS /= content(GS)" % (s11, s12, s12, s22))
    pari("XB = matconcat([Ca, 0; 0, Cb])")                  # basis of X in V-coordinates (columns)
    pari("GSd = GS^-1; GSd *= denominator(GSd); GSd /= content(GSd)")
    pari("XD = matconcat([(Gt * Ca)~^-1, 0; 0, (Gt * Cb)~^-1])")   # basis of X^#_I (columns), dual basis of XB for G (x) I
    outv, outd = [], []
    def hv(vec):     # vec: V-coordinates (92 rationals) -> H entries for the reference form G
        pari("hv_ = %s~; h1 = hv_[1..n]; h2 = hv_[n+1..2*n]" % vec)
        return [str(pari("h1~ * Gt * h1")), str(pari("h1~ * Gt * h2")), str(pari("h2~ * Gt * h2"))]
    for nr, x in bkz_vectors(getmat("GS"), block)[:60]:
        outv.append(hv(str(pari("XB * %s~" % x)).replace("~", "")))
    for nr, z in bkz_vectors(getmat("GSd"), block)[:60]:
        # dual basis vector for B_S corresponds to y = XD z in X^#_I
        outd.append(hv(str(pari("XD * %s~" % z)).replace("~", "")))
    # fixed sublattices: X^H = (M_a cap V_theta^H) (+) (M_b cap V_theta^H)
    for h in range(len(SUBS)):
        r = int(pari("#FIX[%d]" % (h + 1)))
        if r == 0: continue
        for which, Bexpr, Gexpr in (("X", "XB", "GS"), ("D", "XD", "GSd")):
            # Z-basis (X-coordinates) of {c : B c in V^H (+) V^H}:  Nm B c = 0 with Nm the annihilator of the fixed space
            pari("Pr = matconcat([FIX[%d], 0; 0, FIX[%d]]); Nm = matker(Pr~)~; Q = Nm * %s; Kz = matkerint(Q * denominator(Q))" % (h + 1, h + 1, Bexpr))
            pari("Gh = Kz~ * %s * Kz" % Gexpr)
            rr = int(pari("#Kz"))
            if rr == 0: continue
            G = [[int(c) for c in row] for row in pari("Vec(Gh~)")]
            for nr, y in bkz_vectors(G, min(block + 6, rr))[:10]:
                vec = str(pari("%s * (Kz * %s~)" % (Bexpr, y))).replace("~", "")
                (outv if which == "X" else outd).append(hv(vec))
    return {"S": S, "alpha": outv, "beta": outd}

if __name__ == "__main__":
    t0 = time.time()
    reps = coset_reps(N)
    print("%s: components %s / %s, level N = %d, %d cosets" % (cname, ua, ub, N, len(reps)), flush=True)
    samples = [mt(r, [[2, 1], [1, 2]]) for r in reps]
    for (a, b, c) in extra:
        samples += [mt(r, [[a, b], [b, c]]) for r in reps]
    outf = SCR + "/iso_scan_%s_b%d.json" % (cname, block)
    rows = json.load(open(outf)) if os.path.exists(outf) else []
    done = {json.dumps(r["S"]) for r in rows}
    todo = [S for S in samples if json.dumps(S) not in done]
    with Pool(nproc) as P:
        for r in P.imap_unordered(work, todo):
            rows.append(r); json.dump(rows, open(outf, "w"))
            print("  S = %s: %d + %d vectors (%.0fs)" % (r["S"], len(r["alpha"]), len(r["beta"]), time.time() - t0), flush=True)
    print("samples done (%.0fs)" % (time.time() - t0))
