#!/usr/bin/env python3
"""Pooled upper bounds for min(L) min(L^*) over the twist families of the PSL2(47)-lattices in the irreducible
representations with End_G = F = Q(sqrt d), d = 2, 3 (PLAN 8.35).

For a class with basis C (L-coordinates), s = sqrt d in End_G, Gf the reference form:  B_a(x, y) = Gf(x, a y),
a = x + y s totally positive.  For v in L write Gf(v, v) = A0, Gf(v, s v) = A1, alpha_+- = (A0 +- A1/sqrt d)/2 >= 0; then
B_a(v, v) = s1(a) alpha_+ + s2(a) alpha_-.  The dual of (L, B_a) is a^-1 L^#  (L^# = dual for Gf), and for y in L^#,
B_a(a^-1 y, a^-1 y) = beta_+/s1(a) + beta_-/s2(a).  Unit translates: alpha(u v) = (s1(u)^2 alpha_+, s2(u)^2 alpha_-).
With rho = s1(a)/s2(a) (scale-free), the product is periodic in log rho with period 4 log s1(eps), eps the fundamental
unit.  RIGOROUS family bound: on a cell [rho_i, rho_i+1] each rho alpha_+ + alpha_- is increasing and beta_+/rho + beta_-
decreasing, so the product is <= min_v f_v(rho_i+1) * min_y g_y(rho_i).
BKZ (block `block`) is run on (L, B_a) and on its dual at `ns` sample twists per period; ALL reduced basis vectors of
every run are pooled.
usage: r92_scanF.py name block ns nproc [class ...]     -> <SCR>/<name>_scan_<class>.json, summary results/r92_poolF.json"""
import sys, os, json, math, time
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
name, block, ns, nproc = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
SCR = os.environ.get("R92_SCRATCH", "/tmp/claude-0/s/163932664219/scratchpad/agentJ")
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
D = json.load(open(SCR + "/%s.json" % name)); d = D["d"]; sd = math.sqrt(d)
CL = json.load(open(SCR + "/%s_classes.json" % name))["classes"]
eps = {2: 1 + math.sqrt(2), 3: 2 + math.sqrt(3)}[d]
PER = 4 * math.log(eps)

SUBS = json.load(open(SCR + "/subgroups.json"))
def prep(cname):
    from r92_common import pari, setmat, getmat
    c = next(c for c in CL if c["name"] == cname)
    setmat("Gf", D["G"]); setmat("sq", D["s"]); pari("C = %s" % c["C"])
    pari("G0 = C~ * Gf * C; G1 = C~ * Gf * sq * C; den = denominator(matconcat([G0, G1])); G0 *= den; G1 *= den")
    pari("SC = C^-1 * sq * C; G0i = G0^-1; H1 = SC * G0i")       # dual: Gf(y,y) = z~ G0i z, Gf(y, s y) = z~ H1 z (scaled by 1/den)
    # fixed sublattices of subgroups H (the generators act by an ANTI-homomorphism: A_{gh} = A_h A_g, so a word is
    # multiplied in reverse order; the image of H is the same subgroup)
    setmat("A1", D["gens"][0]); setmat("A2", D["gens"][1]); pari("M1 = C^-1 * A1 * C; M2 = C^-1 * A2 * C; Ms = [M1, M2, M1^-1, M2^-1]")
    pari("FX = List(); FD = List()")
    for H in SUBS:
        mats = []
        for w in H["words"]:
            idx = [(x if x > 0 else 2 - x) for x in w]          # 1, 2, -1 -> 3, -2 -> 4
            pari("W = matid(92)")
            for i in idx: pari("W = Ms[%d] * W" % i)
            mats.append(str(pari("W")))
        pari("EQ = matconcat(%s~)" % ("[" + ",".join("(%s) - matid(92)" % m for m in mats) + "]"))
        pari("Kx = matkerint(EQ)")
        pari("EQd = matconcat(%s~)" % ("[" + ",".join("((%s)^-1)~ - matid(92)" % m for m in mats) + "]"))
        pari("Kd = matkerint(EQd)")
        pari("listput(FX, Kx); listput(FD, Kd)")
    return pari

def twist(t):
    """rational a = X + Y sqrt d (X, Y integers) with log(s1(a)/s2(a)) close to t; returns (X, Y, exact t)"""
    rho = math.exp(t)
    if abs(t) < 1e-9: return 1, 0, 0.0
    Y = 1 if rho > 1 else -1
    x = sd * (rho + 1) / abs(rho - 1)
    X = round(64 * x); Y = 64 * Y
    g = math.gcd(X, abs(Y)); X //= g; Y //= g
    return X, Y, math.log((X + Y * sd) / (X - Y * sd))

def work(arg):
    cname, t = arg
    from r92_common import bkz_vectors
    pari = prep(cname)
    X, Y, te = twist(t)
    Gm = pari("%d * G0 + %d * G1" % (X, Y)); setmat_ = None
    pari("Ga = %d * G0 + %d * G1; Ga /= content(Ga)" % (X, Y))
    G = [[int(c) for c in r] for r in pari("Vec(Ga~)")]
    vs = bkz_vectors(G, block)
    pari("Gd = Ga^-1; Gd = Gd * denominator(Gd); Gd /= content(Gd)")
    Gdl = [[int(c) for c in r] for r in pari("Vec(Gd~)")]
    ws = bkz_vectors(Gdl, block)
    # fixed sublattices: Gram of Kx under B_a, of Kd under the dual Gram
    for h in range(len(SUBS)):
        r = int(pari("#FX[%d]" % (h + 1)))
        if 0 < r:
            pari("Gh = FX[%d]~ * Ga * FX[%d]" % (h + 1, h + 1))
            for nr, y in bkz_vectors([[int(c) for c in row] for row in pari("Vec(Gh~)")], min(block + 6, r))[:12]:
                pari("yy = FX[%d] * %s~" % (h + 1, y)); vs.append((nr, [int(c) for c in pari("yy")]))
        r = int(pari("#FD[%d]" % (h + 1)))
        if 0 < r:
            pari("Gh = FD[%d]~ * Gd * FD[%d]" % (h + 1, h + 1))
            for nr, y in bkz_vectors([[int(c) for c in row] for row in pari("Vec(Gh~)")], min(block + 6, r))[:12]:
                pari("yy = FD[%d] * %s~" % (h + 1, y)); ws.append((nr, [int(c) for c in pari("yy")]))
    out = {"t": te, "a": [X, Y], "alpha": [], "beta": []}
    for _, x in vs:
        pari("xv = %s~" % x)
        A0 = Fraction(str(pari("xv~ * G0 * xv"))); A1 = Fraction(str(pari("xv~ * G0 * SC * xv")))
        out["alpha"].append([str(A0), str(A1)])
    for _, z in ws:
        pari("zv = %s~" % z)
        B0 = Fraction(str(pari("zv~ * G0i * zv"))); B1 = Fraction(str(pari("zv~ * H1 * zv")))
        out["beta"].append([str(B0), str(B1)])
    return out

def pm(A):
    A0, A1 = float(Fraction(A[0])), float(Fraction(A[1]))
    return ((A0 + A1 / sd) / 2, (A0 - A1 / sd) / 2)

def bound_curve(rows, K=4000, kmax=3):
    """rigorous bound over one period (cells in log rho of width PER/K), and the pooled value at the samples"""
    import numpy as np
    al = np.array([pm(a) for r in rows for a in r["alpha"]]); be = np.array([pm(b) for r in rows for b in r["beta"]])
    assert al.min() > -1e-9 and be.min() > -1e-9
    u2 = eps ** 2
    alk = np.concatenate([al * np.array([u2 ** k, u2 ** -k]) for k in range(-kmax, kmax + 1)])
    bek = np.concatenate([be * np.array([u2 ** k, u2 ** -k]) for k in range(-kmax, kmax + 1)])
    ts = np.linspace(0, PER, K + 1); rho = np.exp(ts)
    f = np.min(alk[:, 0][None, :] * rho[:, None] + alk[:, 1][None, :], axis=1)       # min_v (rho a+ + a-)
    g = np.min(bek[:, 0][None, :] / rho[:, None] + bek[:, 1][None, :], axis=1)
    cell = f[1:] * g[:-1]
    i = int(np.argmax(cell))
    samples = []
    for r in rows:
        rr = math.exp(r["t"])
        fv = float(np.min(alk[:, 0] * rr + alk[:, 1])); gv = float(np.min(bek[:, 0] / rr + bek[:, 1]))
        samples.append(fv * gv)
    return float(cell.max()) * (1 + 1e-9), float(ts[i]), max(samples), float(np.max(f * g))

if __name__ == "__main__":
    names = sys.argv[5:] or [c["name"] for c in CL]
    summ_f = R + "/results/r92_poolF.json"
    summ = json.load(open(summ_f)) if os.path.exists(summ_f) else {}
    for cname in names:
        t0 = time.time(); outf = SCR + "/%s_scan_%s_b%d.json" % (name, cname, block)
        rows = json.load(open(outf)) if os.path.exists(outf) else []
        done = {round(r["t"], 6) for r in rows}
        todo = [(cname, PER * k / ns) for k in range(ns) if round(twist(PER * k / ns)[2], 6) not in done]
        with Pool(nproc) as P:
            for r in P.imap_unordered(work, todo):
                rows.append(r); json.dump(rows, open(outf, "w"))
                print("  %s t=%.3f a=%s: %d+%d vectors (%.0fs)" % (cname, r["t"], r["a"], len(r["alpha"]), len(r["beta"]), time.time() - t0), flush=True)
        fb, targ, samp, gridmax = bound_curve(rows)
        c = next(c for c in CL if c["name"] == cname)
        summ[cname] = {"block": block, "samples": len(rows), "pooled_max_at_samples": samp, "grid_max": gridmax, "family_bound": fb,
                       "argmax_log_rho": targ, "types": c["types"], "dual_types": c["dual_types"], "det_ref": c["det_ref"]}
        print("%s: %d sample twists, BKZ-%d; pooled product at samples <= %.3f; whole real family <= %.3f (at log rho = %.3f)  (%.0fs)"
              % (cname, len(rows), block, samp, fb, targ, time.time() - t0), flush=True)
        json.dump(summ, open(summ_f, "w"), indent=1)
