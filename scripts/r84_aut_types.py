#!/usr/bin/env python3
"""Automorphism types of prime order of the rank-84 prime-level theta-series targets; writes results/aut_types84.md and
results/r84_aut_types.json.

Modelled on scripts/r64_aut_types.py / r80_aut_types.py.  Uses the tests of scripts/aut_types.py (imported, not modified)
with Lemma D for odd f switched on, as for n = 64, 80, 92.  Targets: results/theta_targets_map.json, rank 84,
p = 3, 5, 7, 11, 13 (p = 2: no target, proved there), plus p = 17, 19 (23) if results/r84_theta_n84_p{P}.json exist
(computed by `scripts/theta_targets.py one 84 P fast`, unchanged).

New at rank 84 (phi(m) = 84 is 4 mod 8, and the focus target has level 3 = a prime dividing m):
  * Lemma P for odd Hermitian rank r over Q(zeta_m), m not a prime power: the parity of the sum of the a_P over the primes
    inert in K/K+ is r * par0(m), par0(m) = sum over the primes l | m whose primes are inert in K/K+ of g_l * v_l (different
    exponents); the rank-64/80 scripts used 0, which is right there because par0(m) is even when 8 | phi(m).
  * rank-1 genera with p | m and primes over p fixed by conjugation: exponents c_i with sum c_i = par0(m) mod 2.
Focus: the extremal 3-modular target (3; 42; 16, 16).

Usage: python3 scripts/r84_aut_types.py        (one process; a few minutes)
"""
import sys, os, math, json, itertools
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import aut_types as at
from aut_types import (pari, Target, analyse, survivors, primes_for, order, fmt_list, target_family, fam_solvable, fam_row,
                       std_mass, hminus, Lval, p_patterns, l10, ubin, qbin, compact_types, nq_ranges, table92, why_class,
                       self_checks, eis_genus_check, MARGIN, TIES, D_ODD)

N = 84
OUT = os.path.join(HERE, "..", "results", "aut_types84.md")
OUTJ = os.path.join(HERE, "..", "results", "r84_aut_types.json")
MAP_JSON = os.path.join(HERE, "..", "results", "theta_targets_map.json")
EXTRA = {p: os.path.join(HERE, "..", "results", "r84_theta_n84_p%d.json" % p) for p in (17, 19, 23)}
FOCUS = "(3; 42; 16, 16)"
MASS_CUT = 5                                                   # 'enumerable' = mass < 10^MASS_CUT
phi = lambda m: int(pari.eulerphi(m))
fac = lambda x: " · ".join("%s^%s" % (a, b) if int(b) > 1 else "%s" % a for a, b in zip(*pari.factor(x)))


def load_targets():
    d = json.load(open(MAP_JSON))
    levels = {}
    for p in (2, 3, 5, 7, 11, 13):
        levels[p] = d["levels"]["%d,%d" % (N, p)]
    for p, path in EXTRA.items():
        if os.path.exists(path): levels[p] = json.load(open(path))
    assert not levels[2]["targets"]
    targets = []
    for p, lev in sorted(levels.items()):
        if not lev["targets"]: continue
        assert lev["spaces"] and all(v["full"] for v in lev["spaces"].values()), (p, "space not full")
        for rec in lev["targets"]:
            k, m, mp = rec["k"], rec["m"], rec["mp"]
            fam = target_family(p, N, k, m, mp); T = fam["T"]
            assert fam["free"] == rec["free"] and T == int(lev["T"])
            if fam["A"] is not None:
                if rec["kiss"] is not None:
                    assert [fam["A"][m // 2]] * 2 == rec["kiss"] and [fam["B"][mp // 2]] * 2 == rec["kiss_dual"]
            elif rec.get("cong") is not None:
                assert [list(fam_row(fam, m // 2)), list(fam_row(fam, T + mp // 2))] == rec["cong"]
            t = Target("(p; k; m, m') = (%d; %d; %d, %d)" % (p, k, m, mp), N, p, k, m, mp, fam["A"], fam["B"])
            t.fam = fam; t.rec = rec; t.short = "(%d; %d; %d, %d)" % (p, k, m, mp)
            t.sv = survivors(t)
            targets.append(t)
    return d, levels, targets


def reqg(t): return max(t.rec["gamma"], t.rec["gamma_dual"])
def is_prime_power(m): return len(pari.factor(m)[0]) == 1


def loc(m, l):
    """prime l in K = Q(zeta_m): (a, m1, e, f, g, sc): l^a || m, m1 = m / l^a, l = (P_1 ... P_g)^e with residue degree f,
    sc = the P_i are fixed by complex conjugation (-1 in <l> mod m1; always if m1 <= 2)"""
    a = 0; m1 = m
    while m1 % l == 0: m1 //= l; a += 1
    e = (l - 1) * l ** (a - 1) if a else 1
    f = order(l, m1) if m1 > 2 else 1
    g = phi(m1) // f
    sc = m1 <= 2 or any(pow(l, j, m1) == m1 - 1 for j in range(1, f + 1))
    return a, m1, e, f, g, sc


def par0(m):
    """m not a prime power (K/K+ unramified at all finite primes; a prime of K fixed by conjugation is inert over K+).
    Returns (sum, terms): sum over primes l | m with primes inert in K/K+ of g_l * v_l, v_l = a phi(l^a) - l^(a-1) the
    exponent of the different of Q(zeta_(l^a)) (= v_P(D_K) = v_p+(D_K+) at inert primes)."""
    assert not is_prime_power(m)
    tot = 0; terms = []
    for l in [int(x) for x in pari.factor(m)[0]]:
        a, m1, e, f, g, sc = loc(m, l)
        v = a * phi(l ** a) - l ** (a - 1)
        terms.append((l, a, g, v, sc))
        if sc: tot += g * v
    return tot, terms


def lemmaP_par(m, rk, p):
    """required parity of the sum of a_P over the primes over p inert in K/K+, for a Hermitian Z[zeta_m]-lattice of rank rk
    whose trace form is unimodular outside p; None = impossible.  p does not divide m."""
    if not is_prime_power(m): return (rk * par0(m)[0]) % 2
    q = int(pari.factor(m)[0][0])
    if q == 2: return "both"                                  # not evaluated (does not occur for phi(m) in (28, 42, 84))
    if rk % 2: return None                                    # odd-modular at the ramified prime needs even rank (Lemma B)
    return ((rk // 2) * ((q - 1) // 2)) % 2                   # rk/2 hyperbolic planes at P, (-1, K_P/K+_P) = (-1)^((q-1)/2)


def patterns_unram(m, rk, p, k):
    par = lemmaP_par(m, rk, p)
    if par is None:
        f, g, sc, _ = p_patterns(m, rk, p, k, par=0); return f, g, sc, []
    if par == "both":
        f, g, sc, a = p_patterns(m, rk, p, k, par=0)
        if sc: a = a + p_patterns(m, rk, p, k, par=1)[3]
        return f, g, sc, a
    return p_patterns(m, rk, p, k, par=par)


def patterns_ram1(m, p, k):
    """rank 1, p | m, m not a prime power: exponents (c_i) of a = prod P_i^(c_i) (L^#/L = O/a), a = conj(a) | (p), N a = p^k,
    with the global parity condition  par0(m) + sum over inert P_i of c_i  even.  Returns (e, f, g, sc, patterns)."""
    a, m1, e, f, g, sc = loc(m, p)
    p0 = par0(m)[0] % 2
    pats = []
    if sc:
        for c in itertools.product(range(e + 1), repeat=g):
            if f * sum(c) == k and (sum(c) + p0) % 2 == 0: pats.append(c)
    elif p0 == 0:
        for c in itertools.product(range(e + 1), repeat=g // 2):
            if 2 * f * sum(c) == k: pats.append(c)
    return e, f, g, sc, pats


def orbits(m, p, pats):
    """number of orbits of the patterns under Gal(Q(zeta_m)/Q) (as in r64_aut_types.py)"""
    m1 = m
    while m1 % p == 0: m1 //= p
    if m1 <= 2: return len(set(pats))
    units = [u for u in range(1, m1) if math.gcd(u, m1) == 1]
    H = {pow(p, j, m1) for j in range(m1)}
    if (m1 - 1) not in H: H |= {(-h) % m1 for h in H}
    cos = []
    for u in units:
        c = frozenset((u * h) % m1 for h in H)
        if c not in cos: cos.append(c)
    rep = [min(c) for c in cos]
    idx = {v: i for i, c in enumerate(cos) for v in c}
    if not all(len(pt) == len(cos) for pt in pats): return None
    seen = set(); no = 0
    for pt in pats:
        if pt in seen: continue
        no += 1
        for u in units:
            img = [0] * len(cos)
            for i in range(len(cos)): img[idx[(u * rep[i]) % m1]] = pt[i]
            seen.add(tuple(img))
    return no


def main():
    D_ODD[0] = True
    out = []; P = out.append
    P("# Types of automorphisms of prime order of the rank-84 prime-level targets"); P("")
    P("Generated entirely by `python3 scripts/r84_aut_types.py` (one process); do not edit by hand.  The tests are those of "
      "`scripts/aut_types.py` (imported unchanged), with Lemma D for odd f switched on as for ranks 64, 80, 92.  Method: G. Nebe, "
      "*Automorphisms of extremal unimodular lattices in dimension 72* (arXiv:1409.8473), §3, adapted to p-elementary lattices; lemmas "
      "and proofs in results/aut_types72.md (A, B, C, E, H, T) and results/aut_types92.md (0, D for odd f, T0 for families, P); nothing "
      "in them depends on n except the remark m m'/p ≥ n (here 84).  Lemma P is restated below for odd Hermitian rank (new here).  "
      "**All exclusions are proofs** (Hermite tests: floating-point comparisons with the margins reported under Checks); surviving types are "
      "only *not excluded*.  Labels used below: **[proved]** = follows from the lemmas by the exact computation in the script; "
      "**[computed]** = exact computation of a quantity (L-value, mass, class number formula) whose formula is quoted, not re-proved here; "
      "**[heuristic]** = estimate.")
    P("")
    P("""## Lemma P for rank 84 (restated; new case)

K = ℚ(ζ_m), K⁺ its real subfield, 𝔇 the different.  (L, h) a positive definite Hermitian O_K-lattice of rank r, with the trace form
Tr_(K/ℚ) h; L^# = 𝔇⁻¹L^h its ℤ-dual.  d = det h ∈ K⁺ is totally positive, so Π_v (d, K/K⁺)_v = 1 over the finite places; the symbol
is 1 at split places and (−1)^(v(d)) at inert (unramified) ones.

**(i) m not a prime power** (K/K⁺ unramified at every finite prime; a prime of K fixed by conjugation is inert over K⁺).  Where
L^# = L locally, L^h = 𝔇L and v(d) ≡ r·v(𝔇) (mod 2); at 𝔭 with (L^#/L)_𝔭 of length a_𝔭 over O/𝔭, v(d) ≡ r·v(𝔇) + a_𝔭.  Hence

  **Σ_(𝔭 inert, 𝔭 | det) a_𝔭 ≡ r·par0(m) (mod 2),  par0(m) := Σ_(l | m, primes over l inert in K/K⁺) g_l·(a_l φ(l^(a_l)) − l^(a_l − 1))**

(g_l primes over l, l^(a_l) ∥ m; the bracket is the different exponent of ℚ(ζ_(l^a))).  For r even the right side is 0 (Lemma P of
results/aut_types92.md).  For r odd it is par0(m); the rank-64 and rank-80 files used 0 for r = 1, which is correct there because
par0(m) is even for all their m (8 | φ(m)); for φ(m) = 84 ≡ 4 (mod 8) **par0(m) is odd for m = 129, 147, 172, 196** (table in §7), which
is exactly why an even *unimodular* ideal lattice of rank 84 does not exist while a 3-elementary one can.  The same formula holds for
p | m and r = 1 with a_𝔭 replaced by the exponent c_𝔭 of 𝔭 in 𝔞, L^#/L ≅ O/𝔞.  [proved]

**(ii) m = q^a, q odd** (K/K⁺ ramified exactly at 𝔓 | q), p ≠ q, trace form unimodular at q: L_𝔓 is 𝔓^(odd)-modular, so r is even,
L_𝔓 is a sum of r/2 hyperbolic planes, d ∈ (−1)^(r/2)·N(K_𝔓^×)·(K⁺_𝔓^×)², and (−1, K_𝔓/K⁺_𝔓) = (−1)^((q−1)/2) (tamely ramified, residue
field F_q).  Hence Σ_(𝔭 inert) a_𝔭 ≡ (r/2)(q − 1)/2 (mod 2): Lemma D for m = q, and the same for q^a (used for m = 49).  [proved]
""")
    # ------------------------------------------------------------ checks
    P("## Checks"); P("")
    junk = []
    self_checks(junk)
    P("* Lemmas on known lattices (asserted; Lemma D for odd f switched on):"); P("")
    for line in junk[:3]: P("  " + line)
    P("")
    rows = eis_genus_check()
    P("* Masses (asserted): std_mass(ℤ[ζ₃], rank 2) × local factor at p against the enumerated genus of even quaternary lattices of "
      "determinant p² with pL* ⊆ L: " + "; ".join("p = %d (%s): %d class(es), mass %s" % r for r in rows) + ".")
    assert std_mass(13, 2) == Fr(1, 312) + Fr(1, 676) and std_mass(7, 4) == Fr(1, 35280) + Fr(1, 57624)
    assert std_mass(5, 2) == Fr(1, 600) and std_mass(3, 4) == Fr(1, 155520) and std_mass(3, 2) == Fr(1, 72)
    WASH = {29: 8, 41: 121, 43: 211, 47: 695, 49: 43, 55: 10, 21: 1, 28: 1, 36: 1, 68: 8, 120: 4}
    hm = {m: hminus(m) for m in WASH}
    assert all(hm[m] == WASH[m] for m in WASH)
    HM = {m: hminus(m) for m in (129, 147, 172, 196)}
    assert all(v.denominator == 1 for v in HM.values())
    assert HM[129] % WASH[43] == 0 and HM[172] % WASH[43] == 0 and HM[147] % WASH[49] == 0 and HM[196] % WASH[49] == 0
    P("  Also asserted: mass(ℤ[ζ₁₃], 2) = 1/312 + 1/676, mass(ℤ[ζ₇], 4) = 1/35280 + 1/57624, mass(ℤ[ζ₅], 2) = 1/600, mass(ℤ[ζ₃], 4) = "
      "1/155520, mass(ℤ[ζ₃], 2) = 1/72.  h⁻(m) = 2^(1−d)·|μ_K|·L_(K⁺)(0, χ)·(2 if m is not a prime power) from the exact L-values agrees "
      "with the known values for m = " + ", ".join("%d (%d)" % kv for kv in sorted(WASH.items())) + ".  The four values of degree 84, " +
      ", ".join("h⁻(%d) = %d" % (m, HM[m]) for m in sorted(HM)) + ", were not compared with a printed table here; consistency asserted: "
      "h⁻(43) = 211 divides h⁻(129), h⁻(172) and h⁻(49) = 43 divides h⁻(147), h⁻(196).")
    P("")
    # criterion checks: the Coxeter-Todd lattice K12 (3-modular, rank 12) is an ideal lattice over Q(zeta_21); rank 1 over Q(zeta_28)
    for mm, pp, kk in ((21, 3, 6), (28, 3, 6)):
        assert par0(mm)[0] % 2 == 1
    assert patterns_ram1(21, 3, 6)[4] == [(1,)] and [x[0] for x in patterns_unram(28, 1, 3, 6)[3]] == [(0, 1), (1, 0)]
    assert all(par0(mm)[0] % 2 == 0 for mm in (15, 20, 24, 60, 55, 165))
    chk = [mm for mm in range(6, 1000) if mm % 4 != 2 and not is_prime_power(mm)]
    assert all((par0(mm)[0] % 2 == 0) == (phi(mm) % 8 == 0) for mm in chk)
    P("* Parity criterion (asserted): par0(m) is even for m = 15, 20, 24, 60 (E8), 55, 165 (unimodular ideal lattices found in PLAN 8.36), "
      "and for all %d non-prime-power m < 1000, m ≢ 2 mod 4: par0(m) even ⇔ 8 | φ(m).  For m = 21 and m = 28 (φ = 12): par0 is odd and the "
      "criterion gives exactly the 3-elementary genera of determinant 3⁶ (𝔞 = (√−3) for m = 21; 𝔞 = one of the two primes over 3 for "
      "m = 28), each with h⁻ = 1 class: the Coxeter–Todd lattice K12.  Numerical confirmation: `scripts/r84_ideal_sample.py` (§7)." % len(chk))
    P("")
    MARGIN[0] = 9.0; del TIES[:]
    d, levels, targets = load_targets()
    nper = {p: sum(1 for t in targets if t.p == p) for p in sorted(levels)}
    uniq = [t for t in targets if t.A is not None]
    for t in uniq:
        g = 0
        for x in t.A[1:] + t.B[1:]: g = math.gcd(g, x)
        t.gcd = g
        assert all(fam_solvable(t.fam, q) == (g % q == 0) for q in primes_for(N) if q > 2)
    P("* Theta families: for all %d targets the number of free parameters, the kissing numbers (unique series) and the congruence "
      "classes of the kissing numbers (families) recomputed here agree with the stored target lists (asserted); for the %d unique "
      "series the family test T0 agrees with the gcd test for every odd q ≤ %d (asserted)." % (len(targets), len(uniq), max(primes_for(N))))
    P("")
    P("* Hermite tests are floating-point comparisons of logarithms; smallest margin of a failed inequality: %.1e; %d distinct "
      "comparisons are equalities up to rounding (ranks %s), treated as allowed." % (MARGIN[0], len(set(TIES)),
      ", ".join(map(str, sorted(set(x[1] for x in TIES)))) or "–"))
    P("")
    # ------------------------------------------------------------ 1. targets
    P("## 1. The rank-84 targets"); P("")
    missing = [p for p in (17, 19, 23) if p not in levels]
    P("p = 2: no target (proved in results/theta_targets_map.md).  " +
      ", ".join("p = %d: %d" % kv for kv in sorted(nper.items()) if kv[1]) +
      " targets with k ≤ 42 (the rescaled duals (84 − k; m', m) have the same automorphism types, Lemma 0).  Levels 17, 19: "
      "results/r84_theta_n84_p*.json (results/r84_targets.md)%s.  Required γ ≥ √84 = 9.1652; best known γ in rank 84: 7.367 "
      "(results/theta_targets_map.md)." % ("; **not available when this file was generated: p = %s**" % ", ".join(map(str, missing)) if missing else "")); P("")
    P("Columns 'q = 5', 'q = 7': the n_q of the surviving types; 'q ≥ 11': all surviving types q-(n_q, n_1)-s; 'fpf': odd primes with a "
      "surviving fixed-point-free type (q − 1 | 84 forces q ∈ {3, 5, 7, 13, 29, 43}).  q = 2 and q = 3 survive with fixed points for %d and %d of the %d targets." % (
          sum(1 for t in targets if any(x[0] == 2 and x[2] > 0 for x in t.sv)), sum(1 for t in targets if any(x[0] == 3 and x[2] > 0 for x in t.sv)), len(targets))); P("")
    P("| p | k | m | m' | free | γ(L) | γ(L*) | q = 5: n_q | q = 7: n_q | q ≥ 11: surviving types | fpf |")
    P("|---|---|---|---|---|---|---|---|---|---|---|")
    for t in sorted(targets, key=lambda t: (t.p, reqg(t))):
        r = t.rec
        fpf = sorted(set(q for (q, nq, n1, s) in t.sv if n1 == 0 and q > 2))
        P("| %d | %d | %d | %d | %d | %.4f | %.4f | %s | %s | %s | %s |" % (t.p, t.k, t.m, t.mp, r["free"], r["gamma"], r["gamma_dual"],
          nq_ranges(t.sv, 5) or "–", nq_ranges(t.sv, 7) or "–", compact_types(t.sv, [q for q in primes_for(N) if q >= 11]) or "–",
          ", ".join(map(str, fpf)) or "–"))
    P("")
    # ------------------------------------------------------------ 2. unique theta series
    P("## 2. Targets with a unique theta series"); P("")
    P("| target | a_(m/2), a_(m/2+1) | b_(m'/2), b_(m'/2+1) | gcd of all a_j, b_j (j ≥ 1) |"); P("|---|---|---|---|")
    for t in uniq:
        P("| %s | %s | %s | %d = %s |" % (t.short, ", ".join(str(x) for x in t.A[t.m // 2:t.m // 2 + 2]), ", ".join(str(x) for x in t.B[t.mp // 2:t.mp // 2 + 2]),
          t.gcd, fac(t.gcd)))
    P("")
    # ------------------------------------------------------------ 3. tables
    P("## 3. Full tables for a shortlist"); P("")
    P("All targets with a unique theta series and the cheapest target of each level.  For q = 2, 3 only the surviving n_q are listed."); P("")
    short = uniq + [min((t for t in targets if t.p == p), key=reqg) for p in sorted(levels) if nper[p]]
    seen = set()
    for t in short:
        if t.short in seen: continue
        seen.add(t.short); table92(t, out)
    # ------------------------------------------------------------ 4. primes
    P("## 4. Primes q ≥ 5"); P("")
    P("For each prime q ≥ 5 and each n_q: the targets admitting the type and the tests excluding it for the others (first failing test "
      "group)."); P("")
    P("| q | n_q | n_1 | targets admitting (s) | (p, k)×count | excluded by (number of targets) |"); P("|---|---|---|---|---|---|")
    big = {}; bigwhy = {}
    for q in [q for q in primes_for(N) if q >= 5]:
        ans = [analyse(t, q) for t in targets]
        for nq in range(1, N // (q - 1) + 1):
            n1 = N - (q - 1) * nq; adm = []; why = {}
            for t, an in zip(targets, ans):
                dd = an[(nq, n1)]
                if dd["ok"]: adm.append((t, sorted(dd["ok"])))
                else:
                    w = why_class(dd["why"]); why[w] = why.get(w, 0) + 1
            big[(q, nq)] = adm; bigwhy[(q, nq)] = why
            pk = {}
            for t, ss in adm: pk[(t.p, t.k)] = pk.get((t.p, t.k), 0) + 1
            pks = ", ".join("(%d, %d)×%d" % (a, b, c) for (a, b), c in sorted(pk.items()))
            if len(pk) > 30: pks = ", ".join("p = %d: %d targets" % (pp, sum(c for (a, b), c in pk.items() if a == pp)) for pp in sorted(set(a for a, b in pk)))
            P("| %d | %d | %d | %s | %s | %s |" % (q, nq, n1, "%d (s ∈ {%s})" % (len(adm), ",".join(map(str, sorted(set(x for _, ss in adm for x in ss))))) if adm else "**0**",
              pks or "–", ", ".join("%s: %d" % kv for kv in sorted(why.items())) or "–"))
    P("")
    surv_q = sorted(set(q for (q, nq), adm in big.items() if adm and q >= 11))
    P("**Primes q ≥ 11 surviving for some target:** %s.  [proved: every other prime 11 ≤ q ≤ 83 is impossible for every listed target]" % (", ".join(map(str, surv_q)) or "none")); P("")
    for q in surv_q:
        lines = []
        for nq in range(1, N // (q - 1) + 1):
            adm = big[(q, nq)]
            if adm:
                lines.append("%d-(%d,%d): %d targets: %s" % (q, nq, N - (q - 1) * nq, len(adm), ", ".join(t.short + " s∈{%s}" % ",".join(map(str, ss)) for t, ss in adm[:30]) + (" …" if len(adm) > 30 else "")))
            else:
                lines.append("%d-(%d,%d): none (%s)" % (q, nq, N - (q - 1) * nq, ", ".join("%s: %d" % kv for kv in sorted(bigwhy[(q, nq)].items()))))
        P("**q = %d (φ = %d).**  " % (q, q - 1) + "; ".join(lines) + "."); P("")
    # ------------------------------------------------------------ 5. Hermitian rank <= 3
    P("## 5. Hermitian structures of rank ≤ 3 over cyclotomic fields"); P("")
    ms = [m for m in range(3, 3000) if m % 4 != 2 and phi(m) in (28, 42, 84)]
    assert ms == [29, 43, 49, 129, 147, 172, 196]
    P("A target L is a Hermitian ℤ[ζ_m]-lattice of rank r = 84/φ(m) iff it has an automorphism σ of order m (or 2m, m odd) with "
      "minimal polynomial Φ_m.  Fields (conductor m ≢ 2 mod 4): φ(m) = 28: 29 (rank 3); φ(m) = 42: 43, 49 (rank 2); φ(m) = 84: 129, 147, "
      "172, 196 (rank 1, ideal lattices; 258, 294 are the fields of 129, 147).  There is no m with φ(m) = 14 or 21, so Hermitian ranks 4 and 6 "
      "over cyclotomic fields do not occur; rank 7 is φ(m) = 12 (§6).  Necessary: (a) some integral theta series of the family is ≡ 0 mod "
      "lcm(2, m) (T0); (b) every odd prime q | m has a surviving fixed-point-free type q-(84/(q−1), 0)-0; (c) the pattern condition "
      "(Lemmas C, D, P as restated above) on L^#/L of order p^k."); P("")
    P("| m | φ(m) | rank | par0(m) | std_mass(m, r) | pass T0 | + (b) | p ∤ m: pattern survivors (by level) | p ∣ m: survivors of (a), (b) and, for rank 1, (c) (by level) | %s? |" % FOCUS); P("|---|---|---|---|---|---|---|---|---|---|")
    herm = {}
    bylev = lambda ts: ", ".join("p = %d: %d" % (p, sum(1 for t in ts if t.p == p)) for p in sorted(set(t.p for t in ts))) or "–"
    for m in ms:
        rk = N // phi(m); M = m * (2 if m % 2 else 1)
        passT = [t for t in targets if fam_solvable(t.fam, M)]
        oddq = [q for q in primes_for(m) if q > 2 and m % q == 0]
        passF = [t for t in passT if all(any(x[0] == q and x[1] == N // (q - 1) and x[2] == 0 for x in t.sv) for q in oddq)]
        unram, ram = [], []
        for t in passF:
            if m % t.p:
                pats = patterns_unram(m, rk, t.p, t.k)
                if pats[3]: unram.append((t, pats))
            elif rk == 1:
                e, f, g, sc, pats = patterns_ram1(m, t.p, t.k)
                if pats: ram.append((t, (e, f, g, sc, pats)))
            else:
                ram.append((t, None))
        herm[m] = (rk, passT, passF, unram, ram)
        tf = lambda lst: any(x[0].short == FOCUS for x in lst)
        inF = "yes, 3 unramified" if tf(unram) else "yes, 3 ramified" if tf(ram) else \
              ("no (fails %s)" % ("T0" if not any(t.short == FOCUS for t in passT) else "(b)" if not any(t.short == FOCUS for t in passF) else "(c)"))
        P("| %d | %d | %d | %s | 10^%.2f | %d | %d | %s | %s | %s |" % (m, phi(m), rk, "–" if is_prime_power(m) else "%d (%s)" % (par0(m)[0], "odd" if par0(m)[0] % 2 else "even"),
          l10(std_mass(m, rk)), len(passT), len(passF), bylev([t for t, _ in unram]), bylev([t for t, _ in ram]), inF))
    P("")
    P("m = 29: 29-(3,0)-0 is excluded for every target by Lemma B (odd Hermitian rank over a prime cyclotomic field, 29 ≠ p), so no "
      "target has an element of order 29 at all unless a type with fixed points survives (§4).  [proved]")
    P("")
    P("### Masses, p ∤ m"); P("")
    P("Mass of the genus (one genus per pattern (a_𝔭)) = standard mass × local factor at p (Gaussian binomials for split pairs, unitary "
      "analogues for primes inert over K⁺); standard mass 2^(1 − r φ(m)/2) Π_(j ≤ r) |L_(K⁺)(1 − j, χ^j)| from exact L-values "
      "(scripts/aut_types.py).  [computed]  For m = 43, 49 (rank 2) this is the genus of symplectic type at the ramified prime (trace form "
      "unimodular there); for m = 49 the formula is the one checked for prime m, applied to the prime power 49 (same local group; not "
      "independently checked).  Rank 1: mass = h⁻(m)/|μ_K| for every pattern and mass·|μ_K| = h⁻(m) is the exact number of Hermitian "
      "classes of a non-empty genus (§7).  Rows: targets with a unique theta series, the cheapest target of each level, and every row with "
      "mass < 10^%d; all rows in results/r84_aut_types.json." % MASS_CUT); P("")
    P("| target | m | rank | p in ℚ(ζ_m) | patterns | standard mass | mass (smallest pattern) | mass (all patterns) |"); P("|---|---|---|---|---|---|---|---|")
    small = []; mass_rows = {}
    focusset = set(t.short for t in short)
    for m in ms:
        rk, passT, passF, unram, ram = herm[m]
        for t, (f, g, sc, pats) in unram:
            sm = std_mass(m, rk)
            lams = sorted(l for _, l in pats)
            tot = sm * sum(lams); mn = sm * lams[0]
            mass_rows[(t.short, m)] = (sm, pats, tot)
            for pat, lam in pats:
                if l10(sm * lam) < MASS_CUT: small.append((t.short, m, rk, "p unramified, pattern %s" % (pat,), sm * lam))
            if t.short in focusset or l10(mn) < MASS_CUT:
                P("| %s | %d | %d | f = %d, %s | %s | 10^%.2f | 10^%.2f | 10^%.2f |" % (t.short, m, rk, f,
                  "%d inert over K⁺ (norm %d^%d)" % (g, t.p, f // 2) if sc else "%d conjugate pair(s)" % g,
                  "; ".join(str(x[0]) for x in pats[:6]) + (" …(%d)" % len(pats) if len(pats) > 6 else ""), l10(sm), l10(mn), l10(tot)))
    P("")
    P("### p ∣ m (p ramified in ℚ(ζ_m))"); P("")
    P("Rank 1, m not a prime power: L^#/L ≅ O/𝔞, 𝔞 = 𝔞̄ ∣ (p), N𝔞 = p^k, 𝔞 = Π 𝔓_i^(c_i), 0 ≤ c_i ≤ e; primes fixed by conjugation: "
      "f·Σc_i = k and Σc_i ≡ par0(m) (mod 2) (Lemma P (i)); conjugate pairs: equal exponents, 2f·Σc = k, and par0(m) even.  Every such "
      "genus is non-empty with mass h⁻(m)/|μ_K| and exactly h⁻(m) Hermitian classes (§7).  Rank 2 over ℤ[ζ₄₉] at p = 7: the local "
      "structure at the prime over 7 is not analysed (rows marked 'not computed')."); P("")
    P("| target | m | rank | p = (𝔓₁…𝔓_g)^e | f | 𝔓 fixed by conj. | patterns (c_i) | mass of each genus | Hermitian classes per genus |"); P("|---|---|---|---|---|---|---|---|---|")
    ram_mass = {}
    for m in ms:
        rk, passT, passF, unram, ram = herm[m]
        for t, info in ram:
            w = m * (2 if m % 2 else 1)
            if info is None:
                a, m1, e, f, g, sc = loc(m, t.p)
                ram_mass[(t.short, m)] = dict(rank=rk, mass=None)
                if t.short in focusset: P("| %s | %d | %d | g = %d, e = %d | %d | %s | not computed | not computed | – |" % (t.short, m, rk, g, e, f, "yes" if sc else "no"))
                continue
            e, f, g, sc, pats = info
            sm = std_mass(m, 1)
            forced = len(pats) == 1 and e == 2 and all(x == 1 for x in pats[0])
            ram_mass[(t.short, m)] = dict(rank=1, patterns=[list(c) for c in pats], mass=str(sm), classes=str(sm * w), e=e, f=f, g=g, selfconj=sc, sqrtp_forced=forced)
            for c in pats:
                if l10(sm) < MASS_CUT: small.append((t.short, m, 1, "p ramified, 𝔞 exponents %s" % (c,), sm))
            P("| %s | %d | 1 | g = %d, e = %d | %d | %s | %s%s | %s ≈ 10^%.2f | %s |" % (t.short, m, g, e, f, "yes" if sc else "no",
              "; ".join(str(c) for c in pats[:6]) + (" …(%d)" % len(pats) if len(pats) > 6 else ""),
              " (forced: 𝔞 = (√−%d))" % t.p if forced else "", sm, l10(sm), sm * w))
    P("")
    # ------------------------------------------------------------ 6. focus target
    t3 = next(t for t in targets if t.short == FOCUS)
    P("## 6. The extremal 3-modular target %s" % FOCUS); P("")
    kiss = t3.A[8]
    assert kiss == 119421161244
    P("Unique theta series 1 + %d q^8 + %d q^9 + %d q^10 + … (q = e^(2πiτ), exponent = norm/2; kissing number **119 421 161 244** "
      "[computed, exact; independent recomputation in results/r84_targets.md]).  gcd of all coefficients a_j (1 ≤ j < %d) = %d = %s.  "
      "So T0 (fixed-point-free σ of odd prime order q) can pass only for q ∈ {3, 7, 43}, and an element of order m with characteristic "
      "polynomial a power of Φ_m needs lcm(2, m) | %d.  [proved]" % (t3.A[8], t3.A[9], t3.A[10], t3.fam["T"], t3.gcd, fac(t3.gcd), t3.gcd)); P("")
    sv3 = t3.sv
    P("**Surviving prime orders: %s.**  Types with q ≥ 5: %s.  Fixed-point-free types of prime order: %s." % (
        ", ".join(str(q) for q in primes_for(N) if any(x[0] == q for x in sv3)),
        compact_types(sv3, [q for q in primes_for(N) if q >= 5]) or "none",
        ", ".join("%d-(%d,0)-0" % (q, nq) for (q, nq, n1, s) in sorted(set(sv3)) if n1 == 0) or "none"))
    P("")
    an5 = {q: analyse(t3, q) for q in primes_for(N) if q >= 5}
    P("| q | φ(q) | surviving types q-(n_q, n_1)-s [k_F] (rank of the fixed lattice = n_1) | excluded n_q (reason) |"); P("|---|---|---|---|")
    for q, an in an5.items():
        surv = ["%d-(%d,%d)-%s [k_F ∈ {%s}]" % (q, nq, n1, ",".join(map(str, sorted(dd["ok"]))), fmt_list(sorted(set(x for v in dd["ok"].values() for x in v))))
                for (nq, n1), dd in sorted(an.items()) if dd["ok"]]
        exc = {}
        for (nq, n1), dd in sorted(an.items()):
            if not dd["ok"]: exc.setdefault(dd["why"], []).append(nq)
        P("| %d | %d | %s | %s |" % (q, q - 1, "; ".join(surv) or "**none**", "; ".join("n_q ∈ {%s}: %s" % (fmt_list(v), kk) for kk, v in exc.items())))
    P("")
    q_ok = [q for q, an in an5.items() if any(dd["ok"] for dd in an.values())]
    assert q_ok == [5, 7, 11, 43], q_ok
    assert sorted(k for k in sv3 if k[0] == 43) == [(43, 2, 0, 0)] and sorted(k for k in sv3 if k[0] == 11) == [(11, 8, 4, 4)]
    P("**So the only primes q ≥ 5 that can divide |Aut L| are 5, 7, 11 and 43** [proved].  q = 43 only as 43-(2,0)-0 (rank 2 over ℤ[ζ₄₃]); "
      "q = 11 only as 11-(8,4)-4 (fixed lattice of rank 4, determinant 11⁴·3^(k_F)); q = 7 as 7-(14,0)-0 (rank 14 over ℤ[ζ₇]) or 7-(12,12)-s; "
      "q = 5 only with a fixed lattice of rank 12–36 (5-(21,0) is excluded by Lemma B: odd Hermitian rank).  q = 13 (13-(7,0): Lemma B, odd rank; "
      "13-(n_q ≤ 6, ·): Hermite), q = 17, 19, 23, 29 (29-(3,0): Lemma B; others Hermite), 31, 37, 41 and every q ≥ 47 are impossible.  "
      "The q = 5, 7, 11 types with fixed points are *not excluded* only; Nebe's further tools (genus of the fixed lattice, LP for θ_F) were not applied.")
    P("")
    # remark on SL2(43)
    s3 = sorted(x[3] for x in sv3 if x[:3] == (3, 28, 28)); s7 = sorted(x[3] for x in sv3 if x[:3] == (7, 12, 12))
    assert s3 and s7 and (11, 8, 4, 4) in sv3 and (43, 2, 0, 0) in sv3
    assert any(x[:3] == (2, 40, 44) for x in sv3)
    P("**Remark (SL₂(43), PSL₂(43)); character data from `gap/r84_sl2_43_types.g`, results/r84_sl2_43_types.txt (generic character table) [computed].**  "
      "43 | |Aut L| forces the type 43-(2,0)-0; the natural groups are SL₂(43) (order 2³·3·7·11·43) and PSL₂(43).  The unipotent elements have no "
      "fixed vector only in the characters of degree 42 (cuspidal, 21 of them) and in the two characters ψ, ψ̄ of degree 21 (field ℚ(√−43), not "
      "faithful); the cuspidal characters have character fields of degree 1, 5 or 10, and the rational one, χ, is faithful with Frobenius–Schur "
      "indicator −1.  So the rational representations of dimension 84 without fixed vectors of the elements of order 43 are exactly "
      "**W₁ = 2χ** (SL₂(43), endomorphism ring a quaternion algebra, invariant form unique up to scalars) and **W₂ = 2(ψ + ψ̄)** (PSL₂(43), "
      "endomorphism ring M₂(ℚ(√−43)), a 4-parameter family of invariant forms) [proved from the table].  Fixed-space dimensions of elements "
      "of prime order: on W₁: order 3: 28, 7: 12, 11: 4, 43: 0, −1: 0; on W₂: order 3: 28, 7: 12, 11: 4, 43: 0, involutions: 44.  These are the types "
      "3-(28,28), 7-(12,12), 11-(8,4), 43-(2,0) and 2-(40,44), which **all survive** above (3-(28,28)-s for s ∈ {%s}, 7-(12,12)-s for s ∈ {%s}, "
      "11-(8,4)-4, 43-(2,0)-0): the tests of this file exclude neither module." % (",".join(map(str, s3)), ",".join(map(str, s7))))
    P("")
    P("* **W₁ = 2χ is impossible** [proved, short argument]: |G|₃ = 3 divides χ(1) = 42, so χ has 3-defect zero; hence χ is realisable over ℚ₃, "
      "W₁ ⊗ ℚ₃ ≅ V ⊗ U with V absolutely irreducible of dimension 42 carrying a G-invariant alternating form, U = ℚ₃² with trivial action; V has a "
      "unique G-lattice V₀ up to scalars (V₀/3V₀ is absolutely irreducible), every G-lattice in W₁ ⊗ ℚ₃ is V₀ ⊗ Λ (ℤ₃G maps onto End(V₀)), the "
      "invariant symmetric form is alt ⊗ alt, and (V₀ ⊗ Λ)^# = V₀^# ⊗ Λ^# = 3^c (V₀ ⊗ Λ) because every lattice in a symplectic plane is modular.  "
      "So an SL₂(43)-invariant lattice in W₁ has 3-part of the determinant 3^(84c), never 3^42.")
    P("* **W₂ = 2(ψ + ψ̄): the invariant lattices are classified, and there is exactly one of determinant 3^42; it has a vector of norm 10.**  "
      "E = ℚ(√−43), O its ring of integers (class number 1).  (i) ψ mod 𝔭 is absolutely irreducible for every prime 𝔭 of O: for 𝔭 ∤ 43 because "
      "21 = (q − 1)/2 is the smallest degree of a non-trivial representation of PSL₂(43) in characteristic ≠ 43 (Landazuri–Seitz), for 𝔭 | 43 because "
      "ψ reduces to Sym^20 of the natural module (Brauer–Nesbitt) [quoted, standard].  Hence ψ has a unique G-invariant O-lattice M up to "
      "scalars, M^(#h) = cM with c ∈ E, c^21 ∈ ℚ, so c ∈ ℚ and M is Hermitian unimodular after rescaling: (M, Tr_(E/ℚ) h) is √−43-modular of "
      "rank 42, determinant 43^21.  Restricted to an element of order 43, M is an ideal lattice of ℚ(ζ₄₃), stable under the Galois group of "
      "ℚ(ζ₄₃)/E up to units; as h(ℚ(ζ₄₃)) = 211 is prime to 21·2 this forces M ≅ (𝔓^11, Tr(x ȳ)/43), the Craig lattice A₄₂^(11) (minimum ≥ 22 by Craig's "
      "bound; a vector of norm 22 is found).  (ii) Every G-lattice in W₂ is M ⊗_O Λ, Λ an O-lattice of rank 2, and every invariant form is h_M ⊗ h_Λ, "
      "h_Λ Hermitian (O_𝔭G maps onto End(M_𝔭) for all 𝔭).  (iii) (M ⊗ Λ)^# = M ⊗ Λ', Λ' = (√−43)⁻¹Λ^(#h); determinant p^42 with p inert in E "
      "(p = 3, 5, 7, 19 are) ⇔ Λ'/Λ ≅ O/pO; then (Λ, Tr h_Λ) is an even ℤ-lattice of rank 4 and determinant p², so for p ≤ 7 its minimum is 2 "
      "(Hermite: ≤ √2·√p < 4), Λ = Oe₁ ⊕ Oe₂ with Gram matrix [[1, b], [b̄, c]], b = r/√−43, r² ≡ −p (mod 43), c = (r² + p)/43: **unique up to "
      "isometry**.  So for each p ∈ {3, 5, 7} there is exactly one PSL₂(43)-invariant lattice L_p of determinant p^42 in W₂, the rank-2 Hermitian "
      "ℤ[ζ₄₃]-lattice 𝔓^11 ⊕ 𝔓^11 with form [[1, b], [b̄, c]]/43, and min L_p ≤ min M = 22 (pure tensors).  [proved, given the quoted facts in (i)]")
    tp = os.path.join(HERE, "..", "results", "r84_psl43_tensor.json")
    if os.path.exists(tp):
        td = json.load(open(tp))
        P("")
        P("  (iv) General inert p (needed for p = 19): the minimum 2a of (Λ, Tr h_Λ) satisfies 2a ≤ γ₄·√p = √(2p), a minimal vector e₁ spans a direct "
          "summand (class number 1), so Λ has Gram matrix [[a, b], [b̄, c]] with 1 ≤ a ≤ √(2p)/2, b = β/√−43, β ∈ O modulo a√−43·O, 43ac − N(β) = p: a "
          "finite list containing every isometry class (enumerated by `scripts/r84_psl43_tensor.py enum 43 p NEED`).  Each L = M ⊗_O Λ is p-modular "
          "(L^# ≅ M ⊗ Λ̄ rescaled by 1/p, and complex conjugation of 𝔓^11 identifies M̄ with M), so a target (p; 42; m, m') needs min L ≥ max(m, m') ≥ √(84p).  [proved]")
        P("")
        P("  Computed (`scripts/r84_psl43_tensor.py`, results/r84_psl43_tensor.json; Gram matrices exact, every lattice verified even, of determinant "
          "p^(rank/2) and p-elementary; the short vectors are exact, so the bounds are rigorous):"); P("")
        P("  | q (group PSL₂(q)) | level p | rank | M | lattices Λ (a; β; c) | minimum of L = M ⊗ Λ | needed |"); P("  |---|---|---|---|---|---|---|")
        for key in ("7,3", "19,3"):
            if key in td:
                v = td[key]; q_ = v["p"]
                P("  | %d | 3 | %d | A_%d^(%d) | (1; %d; %d) | = %d (exact, kissing number %d) | control: %s |" % (q_, v["rank"], q_ - 1, v["m"], v["r"], v["c"], v["min_exact"], v["kissing"],
                  "extremal 3-modular of rank 12 has minimum 4: L is the Coxeter–Todd lattice" if q_ == 7 else "an extremal 3-modular lattice of rank 36 would have minimum 8"))
        inert_done = []
        for lv in (3, 5, 7, 19):
            key = "enum 43,%d" % lv
            if key not in td: continue
            v = td[key]; inert_done.append(lv)
            need = next(x for x in range(2, 200, 2) if x * x >= 84 * lv)                  # smallest even integer >= sqrt(84 p)
            assert v["killed"] == v["lattices"] and all(r["min_upper"] < need for r in v["records"]) and v["a_max"] == int((2 * lv) ** 0.5 / 2 + 1e-9)
            P("  | 43 | %d | 84 | A_42^(11) | %s | ≤ %s (exact vectors) | ≥ %d (√(84·%d) = %.2f): **all %d excluded** |" % (lv,
              "; ".join("(%d; %d%s; %d)" % (r["a"], r["beta"][0], " + %dω" % r["beta"][1] if r["beta"][1] else "", r["c"]) for r in v["records"]),
              ", ".join(str(r["min_upper"]) for r in v["records"]), need, lv, (84 * lv) ** 0.5, v["lattices"]))
        P("")
        lev43 = sorted(set(t.p for t, _ in big[(43, 2)]))
        assert set(lev43) <= set(inert_done) and not big[(43, 1)], (lev43, inert_done)
        assert all(int(pari.kronecker(-43, pp)) == -1 for pp in lev43)
        k42 = sorted(t.short for t, _ in big[(43, 2)] if t.k == 42)
        P("  **Consequence: no lattice of any rank-84 target of this file (levels %s) is invariant under SL₂(43) or PSL₂(43).**  Indeed an element of "
          "order 43 must have type 43-(2,0)-0 (43-(1,42) is excluded for every target), which survives only for %d targets, all of level %s (§4), and these "
          "primes are inert in ℚ(√−43); the module is then W₁ or W₂; W₁ is impossible for each of these p (p ∤ |G| or χ of p-defect zero: p = 3, 7 divide "
          "χ(1) = 42 exactly as often as |G|; 5, 19 ∤ |G|); in W₂ the determinant is p^k with 42 | k (|Λ'/Λ| is a power of p²), which leaves the %d targets "
          "with k = 42 (%s%s), and every lattice of the complete lists above has a vector shorter than √(84p).  In particular the extremal 3-modular "
          "lattice of rank 84, if it exists, has no automorphism group SL₂(43) or PSL₂(43); an element of order 43 remains possible only inside a group not "
          "containing PSL₂(43) (the rank-2 ℤ[ζ₄₃]-genus has mass 10^26).  [proved, given the quoted facts in (i); the short vectors are exact]  Side remarks: "
          "the largest min·min* bound in the family is 34²/19 = 60.8 (level 19); for p = 7 BKZ-40 finds no vector of norm < 22 in L₇ (22²/7 = 69.1 < 84 anyway)." % (
              ", ".join(str(pp) for pp in sorted(levels) if nper.get(pp)), len(big[(43, 2)]), ", ".join(map(str, lev43)), len(k42), ", ".join(k42[:8]), " …" if len(k42) > 8 else ""))
    P("")
    # fixed-point-free structures over all cyclotomic fields
    P("### Elements with characteristic polynomial a power of Φ_m (L a Hermitian ℤ[ζ_m]-lattice of rank 84/φ(m))"); P("")
    allm = [m for m in range(3, 400) if m % 4 != 2 and N % phi(m) == 0]
    P("All m ≢ 2 (mod 4) with φ(m) | 84: %s.  T0 needs lcm(2, m) | %d; (b) needs the fixed-point-free type of each odd prime q | m.  "
      "'genus evaluated': for 3 ∤ m all patterns (Lemma P); for 3 | m only the genus with L^# = (√−3)⁻¹L (𝔓-modular at the primes over 3, "
      "i.e. Hermitian unimodular after rescaling at 3; hyperspecial or the stabiliser of a unimodular lattice there), other Jordan types at 3 "
      "are not evaluated.  Masses [computed]." % (", ".join(map(str, allm)), t3.gcd)); P("")
    P("| m | φ(m) | Hermitian rank | T0 | (b) | 3 in ℚ(ζ_m) | parity condition (Lemma P) | genus evaluated | log10 mass |"); P("|---|---|---|---|---|---|---|---|---|")
    focus_rows = {}
    for m in allm:
        rk = N // phi(m); M = m * (2 if m % 2 else 1)
        T0 = t3.gcd % M == 0
        oddq = [q for q in primes_for(m) if q > 2 and m % q == 0]
        b_ok = all(any(x[0] == q and x[1] == N // (q - 1) and x[2] == 0 for x in sv3) for q in oddq)
        a, m1, e, f, g, sc = loc(m, 3)
        desc3 = ("ramified: e = %d, f = %d, g = %d" % (e, f, g) if a else "f = %d, g = %d" % (f, g)) + (", fixed by conj." if sc else ", conjugate pairs")
        par = gen = mass = "–"; lm = None
        if T0 and b_ok:
            if m == 3:
                # unimodular Hermitian Z[omega]-lattices of rank 42: stabiliser at 3 has reductive quotient O_42^eps(F_3), eps = -1
                # (42 = 2*21, discriminant (-1)^21 a non-square mod 3); index factor (3^21 + eps)/2 over the symplectic-type parahoric
                assert std_mass(3, 2) * (3 - 1) / 2 == Fr(1, 72) and std_mass(3, 4) * (9 + 1) / 2 == Fr(1, 6 ** 4 * 24)
                mv = std_mass(3, 42) * (3 ** 21 - 1) / 2; lm = l10(mv)
                par = "none (ℤ[ω]^42 exists)"; gen = "unimodular Hermitian ℤ[ω]-lattices of rank 42 (L^# = (√−3)⁻¹L)"
            elif is_prime_power(m):
                q = int(pari.factor(m)[0][0])
                if q == 2:
                    par = "at 2: by hand, Σa ≡ 21 (see text)"; gen = "not evaluated (local factor at 2)"
                elif q == 3:
                    par = "–"; gen = "not evaluated (3 totally ramified, K/K⁺ ramified at 3)"
                else:
                    pr = lemmaP_par(m, rk, 3); fp, gp, scp, pats = patterns_unram(m, rk, 3, 42)
                    par = "Σa ≡ %d" % pr; gen = "patterns %s" % "; ".join(str(x[0]) for x in pats) if pats else "**none**"
                    if pats: lm = l10(std_mass(m, rk) * min(l for _, l in pats))
            elif a == 0:
                pr = lemmaP_par(m, rk, 3); fp, gp, scp, pats = patterns_unram(m, rk, 3, 42)
                par = "Σa ≡ %d·par0 = %d" % (rk, pr); gen = ("patterns %s" % "; ".join(str(x[0]) for x in pats[:4]) + (" …(%d)" % len(pats) if len(pats) > 4 else "")) if pats else "**none**"
                if pats: lm = l10(std_mass(m, rk) * min(l for _, l in pats))
            else:
                # 3 | m, m not a prime power: P-modular genus (c_i = e/2 at every prime over 3) needs e = 2 and, if the primes are inert,
                # rk * (par0 + g) even
                p0 = par0(m)[0] % 2
                if e != 2: par = "–"; gen = "not evaluated (9 | m)"
                else:
                    okp = ((rk * (p0 + g)) % 2 == 0) if sc else ((rk * p0) % 2 == 0)
                    par = "%d·(par0 + g) = %d·(%d + %d) even" % (rk, rk, p0, g) if sc else "%d·par0 even" % rk
                    gen = "L^# = (√−3)⁻¹L: " + ("non-empty" if okp else "**empty**")
                    if okp: lm = l10(std_mass(m, rk))
        focus_rows[m] = dict(rank=rk, T0=T0, b=b_ok, log10mass=lm, genus=gen, dead=("**" in gen))
        P("| %d | %d | %d | %s | %s | %s | %s | %s | %s |" % (m, phi(m), rk, "pass" if T0 else "**fail**", ("pass" if b_ok else "**fail**") if T0 else "·",
          desc3, par, gen, "%.2f" % lm if lm is not None else "–"))
    P("")
    P("m = 4 (Gaussian structure, rank 42): at 2 the trace form is unimodular, so L^h = 𝔇L = 2L and h' = 2h is unimodular with "
      "h'(x, x) = Tr h(x, x) even, i.e. an even unimodular ℤ₂[i]-lattice: a sum of 21 hyperbolic planes, d ∈ (−1)^21·N; (−1, ℚ₂(i)/ℚ₂) = −1; "
      "at 3 (inert) the symbol is (−1)^a with a = 21: product +1, consistent — not excluded (hand computation, not in the script; no mass "
      "evaluated).  m = 3: the order-3 element acting fixed-point-freely makes L a ℤ[ω]-lattice of rank 42; "
      "from 3L^# ⊆ L ⊆ L^# the Jordan decomposition at 𝔓 = (√−3) of L^h has scales 𝔓^(−1), 𝔓^0, 𝔓^1 of ranks (2j, 42 − 4j, 2j), "
      "0 ≤ j ≤ 10 (odd scales have even rank; k = 42 forces equal outer ranks) [proved]; j = 0 is the *Hermitian unimodular Eisenstein lattice of "
      "rank 42*.  The other j are not excluded: a 3-modular lattice with a fixed-point-free element of order 3 need not be Hermitian unimodular.  "
      "Mass of the unimodular genus: std_mass(3, 42)·(3^21 − 1)/2 (index of the stabiliser, reductive quotient O⁻₄₂(F₃), relative to the "
      "symplectic-type parahoric; formula checked here on ranks 2 and 4: 1/72 = 1/|Aut ℤ[ω]²|, 1/31104 = 1/|Aut ℤ[ω]⁴|).")
    P("")
    # ------------------------------------------------------------ 7. rank-1 genera
    P("## 7. Ideal lattices: the rank-1 genera over ℚ(ζ_m), φ(m) = 84"); P("")
    P("""K = ℚ(ζ_m), m ∈ {129, 147, 172, 196} (m = 258, 294 give the fields of 129, 147), K⁺ of degree 42, 𝔇 = 𝔇_(K⁺)O_K the different,
U = O_K^×, U⁺ = O_(K⁺)^×, Q = [U : μ_K U⁺] = 2 (m not a prime power).  A rank-1 Hermitian lattice is L = (J, Tr_(K/ℚ)(a x ȳ)), J a
fractional ideal, a ∈ K⁺ totally positive; it is always even (Tr_(K/ℚ)(a x x̄) = 2 Tr_(K⁺/ℚ)(a x x̄)), and

  **L^# = (a J̄ 𝔇)⁻¹, so L^#/L ≅ O/𝔞 with 𝔞 = a J J̄ 𝔇.**

**Precise condition for the 3-modular target.**  L^# ⊇ L ⊇ 3L^#, |L^#/L| = 3^42 ⇔ 𝔞 = 𝔞̄ | (3), N𝔞 = 3^42.
* m = 129 = 3·43 and m = 147 = 3·49: 3 = 𝔓², 𝔓 = (√−3) the only prime over 3 (3 is a primitive root mod 43 and mod 49), f = 42.
  **𝔞 = 𝔓 = (√−3) is forced: a J J̄ 𝔇 = (√−3)**, i.e. L^# = (√−3)⁻¹L, and L is then 3-modular in the strong sense (multiplication by √−3 is
  a similarity L^# → L of norm 3).
* m = 172 = 4·43 and m = 196 = 4·49: 3 is unramified, f = 42, (3) = 𝔭₁𝔭₂ with 𝔭_i = 𝔭̄_i (−1 ≡ 3^21); **𝔞 = 𝔭₁ or 𝔭₂: a J J̄ 𝔇 = 𝔭_i**
  (the two genera are exchanged by Gal(K/ℚ), hence consist of ℤ-isometric lattices).  Here 3-modularity (L ≅ √3 L^#) is not automatic:
  it is an extra condition on the class.

**Proposition 1 (non-emptiness).**  Let 𝔞⁺ be an ideal of K⁺ with 𝔞 = 𝔞⁺O_K.  The genus {(J, a): a J J̄ 𝔇 = 𝔞} is non-empty iff the Artin
symbol of 𝔞⁺𝔇_(K⁺)⁻¹ in Gal(K/K⁺) is trivial, i.e. iff  **Σ_(𝔮 inert in K/K⁺) v_𝔮(𝔞⁺) ≡ par0(m) (mod 2)**.
*Proof.* Needed: N_(K/K⁺)(J)·(a) = 𝔞⁺𝔇_(K⁺)⁻¹ with a ≫ 0, i.e. the narrow class of 𝔞⁺𝔇_(K⁺)⁻¹ lies in N(Cl(K)).  K/K⁺ is unramified at all
finite primes, so by class field theory N(Cl(K)) is the kernel of the Artin map Cl⁺_nar(K⁺) → Gal(K/K⁺), and the Artin symbol of a prime 𝔮
is trivial iff 𝔮 splits.  ∎  [proved]

**Proposition 2 (class number).**  A non-empty rank-1 genus has exactly 2h⁻(m)/Q = h⁻(m) Hermitian classes; each has unitary group μ_K,
so the mass is h⁻(m)/|μ_K| = std_mass(m, 1).  *Proof:* results/aut_types64.md §7 (the proof there does not use 𝔞 = 1).  ∎  [proved, given
the analytic class number formula for h⁻]

ℤ-isometry classes: Gal(K/ℚ) (order 84) acts on the Hermitian classes of the union of the conjugate genera and conjugate lattices are
ℤ-isometric, so the number of ℤ-isometry classes is at most the number of Galois orbits and (if no further coincidences) about
h⁻·(number of genera)/84.""")
    P("")
    P("| m | l: (a, g_l, v_l, inert in K/K⁺?) | par0(m) | 3 in K | genera for %s | h⁻(m) | mass = h⁻/|μ_K| | Hermitian classes per genus | ≈ Galois orbits (all genera) |" % FOCUS); P("|---|---|---|---|---|---|---|---|---|")
    r1 = {}
    for m in (129, 147, 172, 196):
        tot, terms = par0(m)
        a, m1, e, f, g, sc = loc(m, 3)
        w = m * (2 if m % 2 else 1)
        if a: pats = patterns_ram1(m, 3, 42)[4]
        else: pats = [x[0] for x in patterns_unram(m, 1, 3, 42)[3]]
        h = HM[m]; assert std_mass(m, 1) * w == h
        ngen = len(pats)
        r1[m] = dict(h_minus=int(h), h_minus_factored=fac(int(h)), mass=str(Fr(int(h), w)), mass_float=float(Fr(int(h), w)), mu=w, genera=[list(x) for x in pats],
                     par0=tot, hermitian_classes_per_genus=int(h), galois_orbits_approx=int(h) * ngen / 84.0,
                     T0=bool(t3.gcd % w == 0), in_focus=any(x[0] is t3 for x in herm[m][3] + herm[m][4]))
        P("| %d | %s | %d (odd) | %s | %d: %s | %d = %s | %s ≈ %.1f | %d | %.0f |" % (m, "; ".join("%d: (%d, %d, %d, %s)" % (l, aa, gg, v, "yes" if s_ else "no") for l, aa, gg, v, s_ in terms), tot,
          "𝔓², f = 42" if a else "𝔭₁𝔭₂, f = 42, both inert over K⁺", ngen, "; ".join("c = %s" % (x,) for x in pats), h, fac(int(h)), Fr(int(h), w), float(Fr(int(h), w)), h, int(h) * ngen / 84.0))
        assert tot % 2 == 1 and ngen == (1 if a else 2) and r1[m]["T0"] and r1[m]["in_focus"]
    P("")
    P("**All four fields pass every necessary condition for %s** (T0: lcm(2, m) | %d; (b): 3-(42,0)-0, 7-(14,0)-0, 43-(2,0)-0 survive; (c): the "
      "genera above are non-empty by Proposition 1) [proved].  **The even unimodular rank-1 genus is empty for all four (par0 odd), and for the "
      "same reason no target of level p ∤ m whose primes over p split in K/K⁺ is an ideal lattice.**" % (FOCUS, t3.gcd))
    P("")
    P("**Enumerability.**  mass < 10^%d: %s.  %s.  Enumerating a genus means running through ker(N: Cl(K) → Cl⁺_nar(K⁺)) "
      "(h⁻·h⁺·2/h⁺_nar classes [J]) with [U⁺_(≫0) : N(U)] forms each; this needs Cl(ℚ(ζ_m)) in degree 84 (for comparison: ℚ(ζ₁₆₅), degree 80, "
      "h = 92620 took 4934 s of bnfinit, GRH-conditional; here h⁻ is 60 to 8500 times larger, and each Hermitian class needs a lattice reduction in "
      "dimension 84).  Not attempted here.  [heuristic: cost]" % (MASS_CUT,
      ", ".join("m = %d (mass %.4g, %d Hermitian classes, ≈ %.0f Galois orbits)" % (m, v["mass_float"], v["h_minus"], v["galois_orbits_approx"]) for m, v in r1.items() if v["mass_float"] < 10 ** MASS_CUT) or "none",
      "Above 10^%d: " % MASS_CUT + ", ".join("m = %d (mass %.4g, %d classes)" % (m, v["mass_float"], v["h_minus"]) for m, v in r1.items() if v["mass_float"] >= 10 ** MASS_CUT)))
    P("")
    sp = os.path.join(HERE, "..", "results", "r84_ideal_sample.json")
    if os.path.exists(sp):
        sd = json.load(open(sp))
        P("**Explicit lattices (sample, `scripts/r84_ideal_sample.py`, results/r84_ideal_sample.json)** [computed; the lattices are verified exactly: "
          "integral, even, determinant 3^(φ(m)/2), 3L^# ⊆ L].  J = O and J = (ℓ, ζ − r) for the first primes ℓ ≡ 1 (mod m); a from bnfisprincipal in "
          "K⁺ (degree φ(m)/2) and a unit correcting the signs; forms a·u, u totally positive units modulo squares.  'min ≤' is the smallest norm "
          "found by BKZ (an exact vector, so an upper bound; **no lower bound is proved**).  A lattice is *killed* for the target when a vector of "
          "norm < 16 is found."); P("")
        P("| m | h⁺ | [U⁺_(≫0) : U⁺²] | classes [J] tried | with a form | lattices | upper bounds for the minimum (sorted) | killed (min < 16) | not killed |"); P("|---|---|---|---|---|---|---|---|---|")
        for mm, v in sorted(sd.items(), key=lambda kv: int(kv[0])):
            ub = v["min_upper_bounds"]; tgt = 16 if int(mm) > 30 else None
            P("| %s | %s | %d | %d | %d | %d | %s | %s | %s |" % (mm, v["h_plus"], v["tp_units_mod_squares"], v["classes_tried"], v["classes_with_form"], v["lattices"],
              ", ".join(map(str, ub)), sum(1 for x in ub if x < 16) if tgt else "– (control: Coxeter–Todd lattice K12, min 4, kissing 756, found for every class)",
              sum(1 for x in ub if x >= 16) if tgt else "–"))
        P("")
        P("m = 21 is the control (the unique class of the genus must be K12).  For the degree-84 fields the sample shows that the genera are "
          "non-empty in practice and that the classes sampled are not the target unless listed as 'not killed' (those are undecided: stronger "
          "reduction or enumeration needed).  The sample is a negligible part of the genus (h⁻ classes).")
        P("")
    # heuristic expected number of short vectors
    lgV = 42 * math.log10(math.pi) - math.lgamma(43) / math.log(10)
    avg14 = lgV + 42 * math.log10(14) - 21 * math.log10(3)
    r0 = 10 ** ((21 * math.log10(3) - lgV) / 42)
    P("**Heuristic warning.**  In the ℤ-genus of 3-elementary lattices of determinant 3^42 the average number of non-zero vectors of norm ≤ 14 is "
      "about vol(B₈₄(√14))/3^21 ≈ 10^%.2f (Siegel), and the norm at which this average is 1 is %.2f: a lattice of minimum 16 is far above "
      "the average of its genus (unlike the Leech lattice among ideal lattices of ℚ(ζ₃₅), where the average number of roots is ≈ 95).  Divided by "
      "|μ_K| ≤ 294 this is still 10^%.1f expected orbits of vectors of norm ≤ 14 per ideal lattice, so if ideal lattices behave like random members "
      "of the genus none of the ≈ 10^7 classes above has minimum 16.  This is a heuristic, not a proof; the same heuristic applies to every target "
      "of the project (min·min* ≥ n is above the Minkowski–Hlawka average) and the ζ₁₆₅ enumeration at rank 80 (minima 8–18, target 20) is "
      "consistent with it.  [heuristic]" % (avg14, r0, avg14 - math.log10(294)))
    P("")
    # ------------------------------------------------------------ summary
    P("## Summary"); P("")
    P("* %d targets (%s; k ≤ 42).%s" % (len(targets), ", ".join("p = %d: %d" % kv for kv in sorted(nper.items()) if kv[1]),
      "  Levels not available: %s." % ", ".join(map(str, missing)) if missing else ""))
    P("* **Primes q ≥ 11 that can divide |Aut L| for some target: %s.  Every other prime 11 ≤ q ≤ 83 is impossible for every target** [proved]." % (", ".join(map(str, surv_q)) or "none"))
    for q in [5, 7] + surv_q:
        P("* q = %d: " % q + "; ".join("%d-(%d,%d): %d targets%s" % (q, nq, N - (q - 1) * nq, len(big[(q, nq)]),
          " (%s)" % ", ".join(t.short for t, _ in big[(q, nq)][:6]) + (" …" if len(big[(q, nq)]) > 6 else "") if big[(q, nq)] else "")
          for nq in range(1, N // (q - 1) + 1) if big[(q, nq)]) + ".")
    t3sv = sorted(set((q, nq, n1, s) for (q, nq, n1, s) in t3.sv if q >= 5))
    P("* **%s (extremal 3-modular, kissing number 119 421 161 244): prime orders %s; types with q ≥ 5: %s** [proved exclusions].  "
      "Fixed-point-free prime-order types: 3-(42,0)-0, 7-(14,0)-0, 43-(2,0)-0 (and −1).  Excluded: q = 13, 17, 19, 23, 29, 31, 37, 41, 47–83; "
      "5-(21,0), 13-(7,0), 29-(3,0) by Lemma B (odd Hermitian rank)." % (FOCUS, ", ".join(str(q) for q in primes_for(N) if any(x[0] == q for x in sv3)),
      ", ".join("%d-(%d,%d)-%d" % x for x in t3sv) or "none"))
    P("* Hermitian structures of %s over cyclotomic fields with T0, (b), (c) passing: %s (rank in brackets).  log10 of the masses of the "
      "evaluated genera: %s." % (FOCUS, ", ".join("%d [%d]" % (m, v["rank"]) for m, v in focus_rows.items() if v["T0"] and v["b"] and not v["dead"]),
      ", ".join("m = %d: %.1f" % (m, v["log10mass"]) for m, v in focus_rows.items() if v["log10mass"] is not None)))
    P("* **Ideal lattices (rank 1): all four fields ℚ(ζ₁₂₉), ℚ(ζ₁₄₇), ℚ(ζ₁₇₂), ℚ(ζ₁₉₆) carry non-empty 3-elementary genera of determinant 3^42** "
      "[proved]: h⁻ = %s.  Only m = 147 has mass < 10^5 (≈ %.0f; 5 874 617 Hermitian classes, ≈ 70 000 Galois orbits); m = 129 has mass ≈ %.0f.  "
      "Not enumerated (class group of a degree-84 field needed)." % (", ".join("%d (m = %d)" % (v["h_minus"], m) for m, v in r1.items()), r1[147]["mass_float"], r1[129]["mass_float"]))
    P("* Rank 2 (ℤ[ζ₄₃], ℤ[ζ₄₉]): genera of mass 10^%.1f and 10^%.1f for %s — not enumerable.  Rank 3 (ℤ[ζ₂₉]): excluded.  Rank 7 (ℤ[ζ₂₁], "
      "ℤ[ζ₂₈], ℤ[ζ₃₆]), rank 14 (ℤ[ζ₇]), rank 42 (ℤ[ω]): masses in the table of §6, all astronomically large." % (
          focus_rows[43]["log10mass"], focus_rows[49]["log10mass"], FOCUS))
    P("")
    # small genera over all targets
    P("## Genera of Hermitian rank ≤ 3 with mass < 10^%d, all targets" % MASS_CUT); P("")
    grp = {}
    for (ts, m, rk, desc, mv) in small: grp.setdefault((m, rk, str(mv)), {}).setdefault(ts, []).append(desc)
    if not grp: P("None.")
    else:
        P("One genus per pattern.  All are of rank 1 (asserted); mass = h⁻(m)/|μ_K|; * = p ramified."); P("")
        P("| m | rank | mass | ≈ | Hermitian classes per genus | targets: number of patterns (Galois orbits of patterns) |"); P("|---|---|---|---|---|---|")
        t_by = {t.short: t for t in targets}
        for (m, rk, mv), dct in sorted(grp.items(), key=lambda kv: (kv[0][0], Fr(kv[0][2]))):
            assert rk == 1
            w = m * (2 if m % 2 else 1); cells = []
            for ts in sorted(dct, key=lambda x: (x != FOCUS, x)):
                t = t_by[ts]
                if (ts, m) in mass_rows: pats = [tuple(pp[0]) for pp in mass_rows[(ts, m)][1]]; ramf = False
                else: pats = [tuple(c) for c in ram_mass[(ts, m)]["patterns"]]; ramf = True
                no = orbits(m, t.p, pats)
                cells.append("%s%s: %d (%s)" % ("**%s**" % ts if ts == FOCUS else ts, "*" if ramf else "", len(pats), no if no is not None else "?"))
            P("| %d | %d | %s | %.4g | %s | %d targets: %s |" % (m, rk, mv, float(Fr(mv)), Fr(mv) * w, len(dct), "; ".join(cells[:25]) + (" …" if len(cells) > 25 else "")))
    P("")
    text = "\n".join(out)
    with open(OUT, "w") as fh: fh.write(text + "\n")
    json.dump({"targets": len(targets), "levels": sorted(p for p in levels if nper.get(p)), "levels_missing": missing, "surviving_q_ge_11": surv_q,
               "focus": dict(target=FOCUS, kissing=kiss, gcd=t3.gcd, types_q_ge_5=[list(x) for x in t3sv], cyclotomic=focus_rows),
               "rank1": r1,
               "herm": {str(m): dict(rank=v[0], passT=[t.short for t in v[1]], passF=[t.short for t in v[2]],
                                     unram=[t.short for t, _ in v[3]], ram=[t.short for t, _ in v[4]]) for m, v in herm.items()},
               "ramified": {"%s|%d" % k: v for k, v in ram_mass.items()},
               "masses": {"%s|%d" % k: dict(std=str(v[0]), n_patterns=len(v[1]), patterns_first10=[[list(a), str(b)] for a, b in v[1][:10]],
                                            total=str(v[2])) for k, v in mass_rows.items()}},
              open(OUTJ, "w"), indent=1)
    print("wrote %s (%d lines)" % (OUT, len(out)))


if __name__ == "__main__":
    main()
