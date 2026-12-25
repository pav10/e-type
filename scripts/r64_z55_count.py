#!/usr/bin/env python3
"""Number of Hermitian classes of unimodular rank-1 lattices over K = Q(zeta_m), m not a prime power (results/aut_types64.md, §7).

Prediction: 2 h^- / Q = h^- classes (Q = 2), = mass * |mu_K|.  Here everything is computed on K+ (degree phi(m)/2):
  h+, the narrow class number h+_nar (bnrinit with all real places in the modulus), s = [U+_{>>0} : U+^2] (signs of the units),
  and Q from the unit eps = 1 - zeta (a unit since m is not a prime power): Q = 2 iff N(eps) = 2 - zeta - zeta^-1 is not a square in U+.
Then: classes [J] with a form = 2 h / h+_nar (if any), forms per class = s / Q, classes = product = 2 h^- / Q.
h = h(Q(zeta_m)) is taken as h^- h+ with h^- from the exact L-value (scripts/aut_types.py), not from a bnfinit of K.
usage: r64_z55_count.py [m ...]   (default 55; writes results/r64_z55_count.json)"""
import sys, os, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from aut_types import hminus, pari

ms = [int(a) for a in sys.argv[1:]] or [55]
res = {}
for m in ms:
    pari("m = %d" % m)
    pari("g = minpoly(Mod(x, polcyclo(m)) + Mod(x, polcyclo(m))^(m-1)); Kp = bnfinit(subst(polredbest(g), x, y), 1); d = poldegree(Kp.pol)")
    hp = int(pari("Kp.no"))
    hnar = int(pari("bnrclassno(Kp, [1, vector(d, i, 1)])"))
    # signs (+-1, converted to F2) of -1 and the fundamental units at the d real places: F2-rank of the sign map
    pari("S = bnfsignunit(Kp); S = matconcat([vectorv(d, i, -1), S]); r = matrank(Mod(apply(t -> (1 - t) / 2, S), 2))")
    sgnrank = int(pari("r"))
    s = 2 ** (d_ := int(pari("d"))) // 2 ** sgnrank                       # [U+ : U+^2] = 2^d, [U+ : U+_{>>0}] = 2^rank
    # Q: is N(1 - zeta) = 2 - (zeta + zeta^-1) a square in K+ ?  theta := root of Kp.pol; need an embedding of zeta + zeta^-1.
    pari("rt = nfroots(Kp.pol, g); t0 = Mod(lift(rt[1]), Kp.pol); NB = 2 - t0")
    if int(pari("#rt")) == 0: raise SystemExit("no root")
    issq = int(pari("#nfroots(Kp.pol, x^2 - lift(NB)) > 0"))
    Q = 1 if issq else 2
    hm = int(hminus(m)); h = hm * hp
    kerN = 2 * h // hnar; assert 2 * h % hnar == 0, (m, h, hnar)
    forms = s // Q
    classes = kerN * forms
    r = dict(m=m, degree_Kplus=d_, h_minus=hm, h_plus=hp, h_plus_narrow=hnar, sign_rank=sgnrank, s=s, Q=Q,
             J_classes_with_form=kerN, forms_per_class=forms, forms_per_class_mod_squares=s, classes=classes, predicted_2hminus_over_Q=2 * hm // Q)
    assert hnar == hp * s and classes == 2 * hm // Q
    r["summary"] = ("m = %d: h⁻ = %d, h⁺ = %d, h⁺_nar = %d = h⁺·[U⁺_(≫0) : U⁺²] with [U⁺_(≫0) : U⁺²] = %d, Q = %d (N(1 − ζ) %s a square in K⁺); "
                    "classes [J] with a form 2h/h⁺_nar = %d, forms per class [U⁺_(≫0) : N(U)] = %d (modulo U⁺² instead: %d), Hermitian classes = %d "
                    "= 2h⁻/Q (counting a₀ modulo U⁺² would give %d)." % (m, hm, hp, hnar, s, Q, "is" if issq else "is not", kerN, forms, s, classes, kerN * s))
    print(r["summary"], flush=True)
    res[str(m)] = r
out = os.path.join(HERE, "..", "results", "r64_z55_count.json")
res["summary"] = " ".join(v["summary"] for k, v in res.items() if k != "summary")
json.dump(res, open(out, "w"), indent=1)
print("wrote", out)
