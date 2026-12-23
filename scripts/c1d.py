#!/usr/bin/env python3
"""Campaign C1, variant (d), wide survey + screen at rank 64 (5-modular genus, target min 18):
   E (x)_{O_K} J,  E = E8 with O_K-structure (degree-8 CM fields containing K, c = 1),
                   J = O_K-rank 8, O_K-valued Hermitian form, Z-det (5d)^8, Z-min >= 18 (degree-16 CM fields).
Fields: K(zeta_m), cyclotomic fields containing K, and K * F for totally real abelian F (subfields of Q(zeta_m)).
Each bnfinit is limited to TLIM seconds.  Every pair is screened by BKZ-60 for a vector of norm <= 16
(recomputed with Python integers).  Results: results/c1d_d<d>.jsonl, blocks in results/c1d_blocks_d<d>.json.
usage: c1d.py d [d ...]"""
import sys, os, json, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from cysignals.alarm import alarm, cancel_alarm, AlarmInterrupt
from etype.search import *
TLIM = int(os.environ.get("TLIM", 240)); MAXSOL = int(os.environ.get("MAXSOL", 16))
def inv(G):
    mn = int(minimum_exact(G)); return (mn, int(count_short(G, mn)))
def real_subfields(ms, deg):
    out = []
    for m in ms:
        v = pari("polsubcyclo(%d, %d)" % (m, deg))
        v = [v] if v.type() == "t_POL" else list(v)
        for f in v:
            if int(pari.polsturm(f)) == deg:
                g = pari.polredabs(f)
                if all(str(g) != str(h) for _, h in out): out.append(("Q(zeta_%d)+[%d]" % (m, deg), g))
    return out
def fields(K, degL):
    N, t = K; half = degL // 2
    cyc = {4: (5, 8, 12), 8: (15, 16, 20, 24)}[half]
    big = {4: (15, 16, 20, 24), 8: (17, 32, 40, 48, 60)}[half]
    out = [("K(zeta_%d)" % m, "polcyclo(%d)" % m) for m in cyc]
    for m in big:                                            # cyclotomic field containing K
        if int(pari("poldegree(polcompositum(polcyclo(%d), x^2 - %d*x + %d)[1])" % (m, t, N))) == degL:
            out.append(("Q(zeta_%d)" % m, "polcyclo(%d)" % m))
    rm = {4: (15, 16, 20, 24, 17, 21, 28, 35, 39, 40, 13 * 3, 41, 29 * 0 + 33, 44, 56), 8: (17, 32, 40, 48, 60, 51, 64, 68, 80, 85, 96, 120)}[half]
    if os.environ.get("REAL"):
        out += [("K*" + nm, str(f)) for nm, f in real_subfields(rm, half)]
    return out
def classes(K, fam):
    """representatives up to O_K-isometry (qfisom on [G, G(2J - t)])"""
    t = K[1]; reps = []
    for G, J in fam:
        if not any(inv(G) == iv and pari.qfisom([G, G * (2 * J - t)], [H, H * (2 * JH - t)]) != 0 for iv, H, JH in reps):
            reps.append((inv(G), G, J))
    return reps
def family(K, pol, ell, extra):
    alarm(TLIM)
    try:
        return modular_family(K, 0, ell, maxsol=MAXSOL, extra=extra, pol=pol)
    except AlarmInterrupt:
        return None
    except Exception as e:
        return str(e)[:60]
    finally:
        cancel_alarm()
for d in map(int, sys.argv[1:]):
    K = ((d + 1) // 4, 1) if d % 4 == 3 else (d // 4, 0); N, t = K
    sq = "2*et-1" if t == 1 else "et"
    Es, Js = [], []
    for nm, pol in fields(K, 8):
        fam = family(K, pol, 1, "1")
        if not isinstance(fam, list): print("d=%d E %s: %s" % (d, nm, "timeout" if fam is None else fam), flush=True); continue
        good = [(G, J) for G, J in fam if len(G) == 8 and pari.matdet(G) == 1 and is_even(G)]
        cl = classes(K, good)
        Es += [("%s#%d" % (nm, k), G, J) for k, (_, G, J) in enumerate(cl)]
        print("d=%d E %s: %d ideal lattices, %d E8, %d classes over O_K" % (d, nm, len(fam), len(good), len(cl)), flush=True)
    for nm, pol in fields(K, 16):
        t0 = time.time(); fam = family(K, pol, 5, sq)
        if not isinstance(fam, list): print("d=%d J %s: %s" % (d, nm, "timeout" if fam is None else fam), flush=True); continue
        good = [(G, J) for G, J in fam if len(G) == 16 and pari.matdet(G) == (5 * d) ** 8 and is_even(G)]
        ivs = sorted(set(inv(G) for G, J in good))
        cl = classes(K, [(G, J) for G, J in good if inv(G)[0] >= 18])
        print("d=%d J %s: %d ideal lattices; (min, kissing): %s; %d classes with min >= 18  (%.0fs)" % (d, nm, len(fam), ivs, len(cl), time.time() - t0), flush=True)
        Js += [("%s#%d" % (nm, k), iv, G, J) for k, (iv, G, J) in enumerate(cl)]
    save("c1d_blocks_d%d.json" % d, [{"kind": "E", "name": nm, "G": G, "J": J} for nm, G, J in Es] +
         [{"kind": "J", "name": nm, "inv": list(k), "G": G, "J": J} for nm, k, G, J in Js])
    print("d=%d: %d E8-structures, %d J with min >= 18" % (d, len(Es), len(Js)), flush=True)
    out = open(os.path.join(RES, "c1d_d%d.jsonl" % d), "w")
    for nmE, E, JE in Es:
        for nmJ, k, G, J in Js:
            L, JL = tensor_OK(E, JE, G, J, K)
            if not (len(L) == 64 and pari.matdet(L) == 5 ** 32 and is_even(L)):
                print("  %s (x) %s %s: not in the genus" % (nmE, nmJ, k), flush=True); continue
            nr, x = bkz_shortest(L, block=60, target=2, input_coords=True)   # no early stop: report the best vector found
            Li = [[int(L[a, b]) for b in range(64)] for a in range(64)]; x = [int(e) for e in x]
            n = sum(x[a] * Li[a][b] * x[b] for a in range(64) for b in range(64)); assert n == nr
            print("  %s (x) %s %s: shortest found %d  %s" % (nmE, nmJ, k, n, "dead" if n <= 16 else "*** SURVIVOR ***"), flush=True)
            out.write(json.dumps({"d": d, "E": nmE, "J": [nmJ, list(k)], "norm": n, "x": x}) + "\n"); out.flush()
            if n > 16: save("c1d_SURVIVOR_d%d_%s_%s_%d_%d.json" % (d, nmE.replace("*", "").replace("(", "").replace(")", "").replace("+", "p").replace("[", "").replace("]", "").replace("#", "_"), nmJ.replace("*", "").replace("(", "").replace(")", "").replace("+", "p").replace("[", "").replace("]", "").replace("#", "_"), k[0], k[1]), [{"G": L, "J": JL}])
