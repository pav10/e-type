#!/usr/bin/env python3
"""Automorphism types of prime order of the rank-80 prime-level theta-series targets; writes results/aut_types80.md.

Uses the tests of scripts/aut_types.py (imported, not modified; its n = 72 / 92 outputs are therefore unchanged) with
Lemma D for odd f switched on, exactly as for n = 92.  Targets: results/theta_targets_map.json, rank 80, p = 5, 7, 11, 13,
plus the levels p = 17, 19 (and 23 if present) computed for this file by `scripts/theta_targets.py one 80 P fast` and
stored as results/r80_theta_n80_p{P}.json (fast mode: no kissing ranges; the target list can only be longer).

Questions answered: which primes q can be orders of automorphisms of each target; in particular q = 41 (rank 2 over
Z[zeta_41]), q = 11, 17; Hermitian structures of rank <= 2 over cyclotomic fields (phi(m) = 40 or 80) and the exact masses
of their genera (p not dividing m; for p | m the structure is described and the mass is reduced where possible).

Usage: python3 scripts/r80_aut_types.py        (one process; several minutes)
"""
import sys, os, math, json, itertools
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import aut_types as at
from aut_types import (pari, Target, analyse, survivors, primes_for, order, fmt_list, target_family, fam_solvable, fam_row,
                       std_mass, hminus, Lval, p_patterns, l10, ubin, qbin, compact_types, nq_ranges, table92, why_class,
                       self_checks, eis_genus_check, MARGIN, TIES, D_ODD)

N = 80
OUT = os.path.join(HERE, "..", "results", "aut_types80.md")
MAP_JSON = os.path.join(HERE, "..", "results", "theta_targets_map.json")
EXTRA = {p: os.path.join(HERE, "..", "results", "r80_theta_n80_p%d.json" % p) for p in (17, 19, 23)}
FPF_PRIMES = [q for q in primes_for(N) if N % (q - 1) == 0]          # q - 1 | 80


def load_targets():
    d = json.load(open(MAP_JSON))
    levels = {}
    only = [int(x) for x in os.environ.get("R80_LEVELS", "5,7,11,13,17,19,23").split(",")]     # testing only
    for p in (5, 7, 11, 13):
        if p in only: levels[p] = d["levels"]["%d,%d" % (N, p)]
    for p, path in EXTRA.items():
        if os.path.exists(path) and p in only: levels[p] = json.load(open(path))
    targets = []
    for p, lev in sorted(levels.items()):
        assert lev["spaces"] and all(v["full"] for v in lev["spaces"].values()), (p, "space not full")
        for rec in lev["targets"]:
            k, m, mp = rec["k"], rec["m"], rec["mp"]
            fam = target_family(p, N, k, m, mp); T = fam["T"]
            assert fam["free"] == rec["free"] and T == lev["T"]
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


def ramified_info(mf, p):
    """p | mf: m1 = prime-to-p part; e, f, g of p in Q(zeta_mf); whether the primes over p are fixed by conjugation"""
    a = 0; m1 = mf
    while m1 % p == 0: m1 //= p; a += 1
    e = (p - 1) * p ** (a - 1)
    f = order(p, m1) if m1 > 2 else 1
    g = int(pari.eulerphi(m1)) // f
    selfconj = m1 <= 2 or any(pow(p, j, m1) == m1 - 1 for j in range(1, f + 1))
    return m1, e, f, g, selfconj


def main():
    D_ODD[0] = True
    out = []; P = out.append
    P("# Types of automorphisms of prime order of the rank-80 prime-level targets"); P("")
    P("Generated entirely by `python3 scripts/r80_aut_types.py` (one process); do not edit by hand.  The tests are those of "
      "`scripts/aut_types.py` (imported unchanged), with Lemma D for odd f switched on as for rank 92.  Method: G. Nebe, "
      "*Automorphisms of extremal unimodular lattices in dimension 72* (arXiv:1409.8473), §3, adapted to p-elementary lattices; lemmas "
      "and proofs in results/aut_types72.md (A, B, C, E, H, T) and results/aut_types92.md (0, D for odd f, T0 for families, P); nothing "
      "in them depends on n except the remark m m'/p ≥ n (here 80).  **All exclusions are proofs**; surviving types are only not excluded. "
      "Estimates of numbers of lattices from masses are marked as such.")
    P("")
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
    assert hminus(41) == 121 and std_mass(13, 2) == Fr(1, 312) + Fr(1, 676) and std_mass(7, 4) == Fr(1, 35280) + Fr(1, 57624)
    assert std_mass(5, 2) == Fr(1, 600) and std_mass(3, 4) == Fr(1, 155520)
    P("  Also asserted: h⁻(41) = 121 = h(ℚ(ζ₄₁)) (Washington's table), mass(ℤ[ζ₁₃], 2) = 1/312 + 1/676, mass(ℤ[ζ₇], 4) = 1/35280 + 1/57624, "
      "mass(ℤ[ζ₅], 2) = 1/600, mass(ℤ[ζ₃], 4) = 1/155520 (complete genera, as in the rank-72 script).")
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
      "series the family test T0 agrees with the gcd test for every odd q ≤ 79 (asserted)." % (len(targets), len(uniq)))
    P("")
    P("* Hermite tests are floating-point comparisons of logarithms; smallest margin of a failed inequality: %.1e; %d distinct "
      "comparisons are equalities up to rounding (ranks %s), treated as allowed." % (MARGIN[0], len(set(TIES)),
      ", ".join(map(str, sorted(set(x[1] for x in TIES)))) or "–"))
    P("")
    # ------------------------------------------------------------ 1. targets
    P("## 1. The rank-80 targets"); P("")
    P("p = 2, 3: no target (proved in results/theta_targets_map.md).  " +
      ", ".join("p = %d: %d" % kv for kv in sorted(nper.items())) +
      " targets with k ≤ 40 (the rescaled duals (80 − k; m', m) have the same automorphism types, Lemma 0).  Levels 17, 19 (23): "
      "results/r80_theta_n80_p*.json, see results/r80_targets.md.  Required γ ≥ √80 = 8.9443; best known γ in rank 80: 8.0207 "
      "(Mordell–Weil, Shioda j = 0, p = 41: min 14, det 41^12)."); P("")
    P("Columns 'q = 5', 'q = 7': the n_q of the surviving types; 'q ≥ 11': all surviving types q-(n_q, n_1)-s; 'fpf': odd primes with a "
      "surviving fixed-point-free type (q − 1 | 80 forces q ∈ {3, 5, 11, 17, 41}).  q = 2, 3 survive with fixed points for every target."); P("")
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
          t.gcd, str(pari.factor(t.gcd)).replace("Mat", "")))
    P("")
    # ------------------------------------------------------------ 3. tables
    P("## 3. Full tables for a shortlist"); P("")
    P("The cheapest target of each level, all targets with a unique theta series, and the 5-modular target (5; 40; 20, 20).  For q = 2, 3 "
      "only the surviving n_q are listed."); P("")
    short = [min((t for t in targets if t.p == p), key=reqg) for p in sorted(levels) if nper[p]] + uniq
    seen = set()
    for t in short:
        if t.short in seen: continue
        seen.add(t.short); table92(t, out)
    # ------------------------------------------------------------ 4. large primes
    P("## 4. Primes q ≥ 11"); P("")
    P("For each prime q ≥ 11 and each n_q: the targets admitting the type and the tests excluding it for the others (first failing test "
      "group)."); P("")
    P("| q | n_q | n_1 | targets admitting (s) | (p, k)×count | excluded by (number of targets) |"); P("|---|---|---|---|---|---|")
    big = {}; bigwhy = {}
    for q in [q for q in primes_for(N) if q >= 11]:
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
            P("| %d | %d | %d | %s | %s | %s |" % (q, nq, n1, "%d (s ∈ {%s})" % (len(adm), ",".join(map(str, sorted(set(x for _, ss in adm for x in ss))))) if adm else "**0**",
              ", ".join("(%d, %d)×%d" % (a, b, c) for (a, b), c in sorted(pk.items())) or "–", ", ".join("%s: %d" % kv for kv in sorted(why.items())) or "–"))
    P("")
    surv_q = sorted(set(q for (q, nq), adm in big.items() if adm))
    P("**Primes q ≥ 11 surviving for some target:** %s." % (", ".join(map(str, surv_q)) or "none")); P("")
    for q in (41, 17, 11):
        lines = []
        for nq in range(1, N // (q - 1) + 1):
            adm = big[(q, nq)]
            if adm:
                lines.append("%d-(%d,%d): %d targets: %s" % (q, nq, N - (q - 1) * nq, len(adm), ", ".join(t.short + " s∈{%s}" % ",".join(map(str, ss)) for t, ss in adm[:40]) + (" …" if len(adm) > 40 else "")))
            else:
                lines.append("%d-(%d,%d): none (%s)" % (q, nq, N - (q - 1) * nq, ", ".join("%s: %d" % kv for kv in sorted(bigwhy[(q, nq)].items()))))
        P("**q = %d (φ = %d).**  " % (q, q - 1) + "; ".join(lines) + "."); P("")
    # ------------------------------------------------------------ 5. Hermitian rank <= 2
    P("## 5. Hermitian structures of rank ≤ 2 over cyclotomic fields"); P("")
    ms = [m for m in range(3, 3000) if m % 4 != 2 and int(pari.eulerphi(m)) in (40, 80)]
    assert ms == [41, 55, 75, 88, 100, 123, 132, 164, 165, 176, 200, 220, 264, 300]
    P("A target L is a Hermitian ℤ[ζ_m]-lattice of rank r = 80/φ(m) iff it has an automorphism σ of order m (or 2m, m odd) with "
      "minimal polynomial Φ_m.  Fields (conductor m): φ(m) = 40: %s (rank 2); φ(m) = 80: %s (rank 1, ideal lattices).  "
      "Necessary: (a) some integral theta series of the family is ≡ 0 mod lcm(2, m) (T0); (b) every odd prime q | m has a surviving "
      "fixed-point-free type q-(80/(q−1), 0)-0 (σ^(m/q) acts without fixed points); (c) for p ∤ m the pattern condition (Lemmas C, D, P) "
      "on L^#/L ≅ ⊕ (O/𝔭)^(a_𝔭) of order p^k." % (", ".join(str(m) for m in ms if int(pari.eulerphi(m)) == 40),
                                                       ", ".join(str(m) for m in ms if int(pari.eulerphi(m)) == 80))); P("")
    P("| m | φ(m) | rank | std_mass(m, r) | pass T0 | + (b) | p ∤ m: pattern survivors (by level) | p ∣ m: survivors of (a), (b) (by level) | (5; 40; 20, 20)? |"); P("|---|---|---|---|---|---|---|---|---|")
    herm = {}
    bylev = lambda ts: ", ".join("p = %d: %d" % (p, sum(1 for t in ts if t.p == p)) for p in sorted(set(t.p for t in ts))) or "–"
    focus = set(t.short for t in short[:len([p for p in levels if nper[p]])]) | {"(5; 40; 20, 20)"}
    for m in ms:
        rk = N // int(pari.eulerphi(m)); M = m * (2 if m % 2 else 1)
        passT = [t for t in targets if fam_solvable(t.fam, M)]
        oddq = [q for q in primes_for(m) if q > 2 and m % q == 0]
        passF = [t for t in passT if all(any(x[0] == q and x[1] == N // (q - 1) and x[2] == 0 for x in t.sv) for q in oddq)]
        unram, ram = [], []
        for t in passF:
            if m % t.p:
                par = ((rk // 2) * ((m - 1) // 2)) % 2 if pari.isprime(m) else 0
                pats = p_patterns(m, rk, t.p, t.k, par=par)
                if pats[3]: unram.append((t, pats))
            else:
                ram.append(t)
        herm[m] = (rk, passT, passF, unram, ram)
        in5 = "unramified" if any(t.short == "(5; 40; 20, 20)" for t, _ in unram) else "5 ramified" if any(t.short == "(5; 40; 20, 20)" for t in ram) else "no"
        P("| %d | %d | %d | 10^%.2f | %d | %d | %s | %s | %s |" % (m, int(pari.eulerphi(m)), rk, l10(std_mass(m, rk)), len(passT), len(passF),
          bylev([t for t, _ in unram]), bylev(ram), in5))
    P("")
    # masses for the unramified survivors
    P("### Masses, p ∤ m"); P("")
    P("Mass of the genus (one genus per pattern (a_𝔭)) = standard mass × local factor at p (Gaussian binomials for split pairs, unitary "
      "analogues for primes inert over K⁺); the standard mass 2^(1 − r φ(m)/2) Π_(j ≤ r) |L_(K⁺)(1 − j, χ^j)| uses exact L-values "
      "(scripts/aut_types.py; checked on complete genera).  For m = q prime the genus is the one of symplectic type at 𝔓 (s = 0).  "
      "Number of classes ≥ mass·lcm(2, m) (Aut ⊇ μ_lcm(2,m)): an estimate, marked ≈."); P("")
    P("Rows for (5; 40; 20, 20) and the cheapest target of each level only (all rows: results/r80_aut_types.json)."); P("")
    P("| target | m | rank | p in ℚ(ζ_m) | patterns | standard mass | mass (smallest pattern) | mass (all patterns) | classes ≳ |"); P("|---|---|---|---|---|---|---|---|---|")
    small = []
    mass_rows = {}
    for m in ms:
        rk, passT, passF, unram, ram = herm[m]
        for t, (f, g, sc, pats) in unram:
            sm = std_mass(m, rk)
            lams = sorted(l for _, l in pats)
            tot = sm * sum(lams); mn = sm * lams[0]
            mass_rows[(t.short, m)] = (sm, pats, tot)
            est = l10(mn) + math.log10(m * (2 if m % 2 else 1))
            if l10(mn) < 4: small.append((t.short, m, mn))
            if t.short in focus: P("| %s | %d | %d | f = %d, %s | %s | 10^%.2f | 10^%.2f | 10^%.2f | 10^%.1f |" % (t.short, m, rk, f,
              "%d inert over K⁺ (norm %d^%d)" % (g, t.p, f // 2) if sc else "%d conjugate pair(s)" % g,
              "; ".join(str(x[0]) for x in pats[:6]) + (" …(%d)" % len(pats) if len(pats) > 6 else ""), l10(sm), l10(mn), l10(tot), est))
    P("")
    # ramified case
    P("### p ∣ m (p ramified in ℚ(ζ_m))"); P("")
    ramrows = []
    for m in ms:
        rk, passT, passF, unram, ram = herm[m]
        for t in ram:
            m1, e, f, g, sc = ramified_info(m, t.p)
            ramrows.append((t, m, rk, m1, e, f, g, sc))
    ram_mass = {}
    if not ramrows:
        P("No target survives (a), (b) for any m divisible by its level p.")
    else:
        P("p = (𝔓₁⋯𝔓_g)^e in ℚ(ζ_m) (residue degree f).  K/K⁺ is unramified at every finite prime (m is not a prime power), so Lemma P "
          "applies with right-hand side 0 at the primes over p fixed by conjugation.  **Rank 1:** L^#/L ≅ O/𝔞 with 𝔞 = 𝔞̄ ∣ (p) "
          "(pL* ⊆ L), N𝔞 = p^k; 𝔞 = Π 𝔓_i^(c_i), 0 ≤ c_i ≤ e.  When 𝔞 = 𝔠𝔠̄ (always for conjugate pairs, and for fixed primes with "
          "even c_i) the map L ↦ 𝔠⁻¹L is a bijection onto the even unimodular ideal lattices (b even because K/K⁺ is unramified at 2), so "
          "the genus has mass std_mass(m, 1) and exactly std_mass(m, 1)·|μ_K| = (number of) Hermitian classes (the unitary group of a "
          "rank-1 lattice is μ_K).  For the 5-modular target (k = 40, p = 5) the pattern c_i = e/2 is 𝔞 = (√5) and L = (J, b_(βa₀)) "
          "with M = (J, b_(a₀)) even unimodular and β = 2 − ζ₅ − ζ₅⁻¹ totally positive (as at rank 72, results/aut_types72.md).  "
          "**Rank 2:** only the √5-modular genus (L^# = (√5)⁻¹L, equivalent to the unimodular genus by scaling with β) is evaluated; "
          "other local types at 𝔓 | 5 are not."); P("")
        P("Rows for the p = 5 targets, (5; 40; 20, 20) and the cheapest target of each level (p ∣ m occurs only for p = 5, 11); all rows in results/r80_aut_types.json."); P("")
        P("| target | m | rank | p = (𝔓₁…𝔓_g)^e | f | 𝔓 fixed by conj. | patterns (c_i) (rank 1) | mass of each genus | Hermitian classes per genus |"); P("|---|---|---|---|---|---|---|---|---|")
        for t, m, rk, m1, e, f, g, sc in ramrows:
            sm = std_mass(m, rk); w = m * (2 if m % 2 else 1)
            if rk == 1:
                pats = []
                if sc:
                    for c in itertools.product(range(e + 1), repeat=g):
                        if f * sum(c) == t.k and sum(c) % 2 == 0: pats.append(c)
                    allcc = all(x % 2 == 0 for c in pats for x in c)
                else:
                    for c in itertools.product(range(e + 1), repeat=g // 2):
                        if 2 * f * sum(c) == t.k: pats.append(c)
                    allcc = True
                pat_s = "; ".join(str(c) for c in pats) or "none"
                forced = (len(pats) == 1 and all(2 * x == e for x in pats[0]))
                ram_mass[(t.short, m)] = dict(rank=1, patterns=[list(c) for c in pats], mass=str(sm), classes=str(sm * w), sqrt5_forced=forced)
                if t.short in focus or t.p == 5: P("| %s | %d | 1 | g = %d, e = %d | %d | %s | %s%s | %s ≈ 10^%.2f%s | %s |" % (t.short, m, g, e, f, "yes" if sc else "no", pat_s,
                  " (forced: 𝔞 = (√5))" if forced else "", sm, l10(sm), "" if allcc else " (𝔠𝔠̄ patterns only)", sm * w))
            else:
                ok5 = (t.p == 5 and 2 * t.k == rk * int(pari.eulerphi(m)))
                ram_mass[(t.short, m)] = dict(rank=2, sqrt5_genus=ok5, mass=str(sm) if ok5 else None)
                if t.short in focus or t.p == 5: P("| %s | %d | 2 | g = %d, e = %d | %d | %s | – | %s | – |" % (t.short, m, g, e, f, "yes" if sc else "no",
                  "√5-modular genus: 10^%.2f; other local types not computed" % l10(sm) if ok5 else ("√5-modular genus impossible (k ≠ 40); not computed" if t.p == 5 else "local factor at the ramified prime not computed")))
    P("")
    # principal family of the 5-modular ideal lattices (scripts/r80_ideal.py)
    idp = os.path.join(HERE, "..", "results", "r80_ideal.json")
    if os.path.exists(idp):
        idr = json.load(open(idp))
        P("**Principal classes (J = O) of the 5-modular ideal lattices** (`scripts/r80_ideal.py`, results/r80_ideal.json): a₀ ≫ 0 with "
          "a₀O = 𝔇⁻¹ is sought among a₁·⟨−1, real cyclotomic units ξ_a⟩ (a₁ an explicit real generator of 𝔇⁻¹).  " + "; ".join(
          "m = %s: %s" % (mm, ("sign map of the cyclotomic units has rank %d < 40 and misses the signs of a₁: no totally positive generator "
                               "in this subgroup (inconclusive for the full unit group)" % r["sign_rank"]) if not r.get("principal_totally_positive") else
                              ("%d lattice(s) (kernel of the sign map of dimension %d); LLL finds vectors of norm %s in L: **killed**" %
                               (r["candidates"], r["kernel_dim"], ", ".join(str(x["lll_min_L"]) for x in r["lattices"]))
                               if all(x["killed"] for x in r["lattices"]) else "%d lattice(s), not all killed: %s" % (r["candidates"], r["lattices"])))
          for mm, r in sorted(idr.items(), key=lambda kv: int(kv[0]))) + ".  The non-principal classes need the class group of a field of "
          "degree 80 (not attempted; bnfinit already failed in degree 72, PLAN 8.31)."); P("")
    # ------------------------------------------------------------ summary data for the cheapest target
    t5 = next(t for t in targets if (t.p, t.k, t.m, t.mp) == (5, 40, 20, 20))
    P("## 6. The cheapest target (5; 40; 20, 20)"); P("")
    sv5 = t5.sv
    P("Surviving prime orders: %s.  Types with q ≥ 7: %s.  Fixed-point-free types: %s." % (
        ", ".join(str(q) for q in primes_for(N) if any(x[0] == q for x in sv5)),
        compact_types(sv5, [q for q in primes_for(N) if q >= 7]) or "none",
        ", ".join("%d-(%d,0)-0" % (q, nq) for (q, nq, n1, s) in sorted(set(sv5)) if n1 == 0) or "none"))
    P("")
    P("Hermitian structures of rank ≤ 2 for this target: %s." % ("; ".join(
        "m = %d (rank %d, %s)" % (m, herm[m][0], "unramified" if any(t is t5 for t, _ in herm[m][3]) else "5 ramified")
        for m in ms if any(t is t5 for t, _ in herm[m][3]) or any(t is t5 for t in herm[m][4])) or "none"))
    P("")
    P("| m | rank | 5 in ℚ(ζ_m) | genera (patterns) | mass of each genus | status |"); P("|---|---|---|---|---|---|")
    for m in ms:
        key = ("(5; 40; 20, 20)", m)
        if key in mass_rows:
            sm, pats, tot = mass_rows[key]
            P("| %d | %d | unramified | %d | %s | %s |" % (m, herm[m][0], len(pats), ", ".join("10^%.2f" % l10(sm * Fr(l)) for _, l in pats),
              "enumerable by mass (< 10^4), needs Cl(ℚ(ζ_m))" if l10(sm * min(Fr(l) for _, l in pats)) < 4 else "not enumerable"))
        elif key in ram_mass:
            v = ram_mass[key]
            if v["rank"] == 1:
                P("| %d | 1 | ramified | %d %s | %s ≈ %.0f | %s |" % (m, len(v["patterns"]), "(𝔞 = (√5) forced)" if v["sqrt5_forced"] else "(c = %s)" % v["patterns"],
                  v["mass"], float(Fr(v["mass"])), "mass < 10^4: %s Hermitian classes per genus if non-empty; needs Cl(ℚ(ζ_m))" % v["classes"] if l10(Fr(v["mass"])) < 4 else "mass ≥ 10^4"))
            else:
                P("| %d | 2 | ramified | √5-modular genus (other local types not computed) | 10^%.2f | not enumerable |" % (m, l10(Fr(v["mass"]))))
    P("")
    # ------------------------------------------------------------ summary
    P("## Summary"); P("")
    q17 = big[(17, 5)]; q41 = big[(41, 2)]
    assert all(t.p == 17 for t, _ in q17) and all((t.p, t.k) == (5, 40) for t, _ in q41)
    assert not any(big[(17, nq)] for nq in range(1, 5)) and not big[(41, 1)]
    assert set(surv_q) <= {11, 13, 17, 41}
    P("* %d targets (%s; k ≤ 40)." % (len(targets), ", ".join("p = %d: %d" % kv for kv in sorted(nper.items()))))
    P("* **Primes q ≥ 11 that can divide |Aut L| for some target: %s.  No prime 19 ≤ q ≤ 79 other than 41 is possible for any target (proof).**" % ", ".join(map(str, surv_q)))
    P("* **q = 41 survives only as 41-(2,0)-0 and only for the two targets (5; 40; 20, 20) and (5; 40; 22, 22)** (rank 2 over ℤ[ζ₄₁], "
      "f = ord₄₁(5) = 20, two primes of K⁺ over 5, both inert in K/K⁺; Lemma C gives k = 20(a₁ + a₂), Lemma D a₁ + a₂ even; T0 passes, "
      "and 41 | gcd of the theta coefficients of (5; 40; 22, 22)).  41-(1,40) is excluded by Hermite for every target.  Excluded at p ≠ 5 by C/D.  "
      "Genus masses (three patterns (2,0), (1,1), (0,2)): standard mass 10^%.2f, total 10^%.2f — not enumerable." % (
          l10(std_mass(41, 2)), l10(mass_rows[("(5; 40; 20, 20)", 41)][2])))
    P("* **q = 17 survives only as 17-(5,0)-0 (fixed-point-free, Hermitian rank 5 over ℤ[ζ₁₇]) and only at level p = 17 = q (%d of the "
      "p = 17 targets); every 17-(n_q, n₁) with n₁ > 0 is excluded by Hermite, and 17-(5,0)-0 at p ≠ 17 by parity (B).**  "
      "q = 11: 11-(7,10)-s (%d targets) and 11-(8,0)-0 (%d targets, Hermitian rank 8).  q = 13: only 13-(6,8)-s (%d targets)." % (
          len(q17), len(big[(11, 7)]), len(big[(11, 8)]), len(big[(13, 6)])))
    t5sv = sorted(set((q, nq, n1) for (q, nq, n1, s) in t5.sv if q >= 7))
    P("* (5; 40; 20, 20): prime orders 2, 3, 5, 7, 11, 13, 41; types with q ≥ 7: %s.  Hermitian structures of rank ≤ 2: rank 2 over "
      "ℚ(ζ_m), m = 41, 55, 75, 88, 100, 132 (masses ≥ 10^10.8, not enumerable) and ideal lattices over ℚ(ζ_m), m = 123, 164, 165, 176, "
      "200, 220, 264, 300.  Among the ideal-lattice genera, m = 165 (𝔞 = (√5) forced; mass 842/3, 92620 Hermitian classes), 220, 264 "
      "and 300 have mass < 10^4; they are not enumerated here (class group of a degree-80 field needed)." % ", ".join("%d-(%d,%d)" % x for x in t5sv))
    P("* Ideal lattices are not special to the cheapest target: every rank-1 genus has mass h⁻(m)/|μ_K| (281 to 5.1·10^5), so any target "
      "passing T0 mod lcm(2, m), (b) and the pattern condition has such a genus (counts in the table of §5).")
    P("")
    P("## Data for the summary"); P("")
    sm_by_m = {}
    for (ts, m, mn) in small: sm_by_m.setdefault(m, [str(mn), []])[1].append(ts)
    for (ts, m), v in ram_mass.items():
        if v.get("mass") and l10(Fr(v["mass"])) < 4: sm_by_m.setdefault(m, [v["mass"], []])[1].append(ts + "*")
    P("* Genera of Hermitian rank ≤ 2 with mass < 10^4 (all of rank 1, i.e. ideal lattices; the mass of a rank-1 genus is std_mass(m, 1) "
      "= h⁻(m)/|μ_K| whatever the target, for every admissible pattern; * = p ramified, 𝔞 = 𝔠𝔠̄ patterns, genus assumed non-empty):")
    for m, (mv, ts) in sorted(sm_by_m.items()):
        P("  * m = %d: mass %s ≈ %.0f per genus, %s Hermitian classes per genus; %d targets: %s%s" % (m, mv, float(Fr(mv)), Fr(mv) * m * (2 if m % 2 else 1),
          len(ts), ", ".join(ts[:12]), " …" if len(ts) > 12 else ""))
    P("* Rank 2 (φ(m) = 40): smallest mass of any genus with p ∤ m over all targets: 10^%.2f (√5-modular genera with 5 | m: ≥ 10^10.81)." % min(l10(v[0] * min(Fr(l) for _, l in v[1])) for (ts, m), v in mass_rows.items() if int(pari.eulerphi(m)) == 40))
    P("* Rank 1 (ideal lattices): mass·|μ_K| is the exact number of Hermitian classes in the genus (= h⁻(m) here); up to ℤ-isometry roughly "
      "a factor φ(m) = 80 fewer (Galois action).  Enumerating them needs the class group of ℚ(ζ_m) (degree 80), which was not attempted.")
    text = "\n".join(out)
    with open(OUT, "w") as fh: fh.write(text + "\n")
    json.dump({"ramified_masses": {"%s|%d" % k: v for k, v in ram_mass.items()}, "targets": len(targets), "surviving_q_ge_11": surv_q,
               "herm": {str(m): dict(rank=v[0], passT=[t.short for t in v[1]], passF=[t.short for t in v[2]],
                                     unram=[t.short for t, _ in v[3]], ram=[t.short for t in v[4]]) for m, v in herm.items()},
               "masses": {"%s|%d" % k: dict(std=str(v[0]), patterns=[[list(a), str(b)] for a, b in v[1]], total=str(v[2])) for k, v in mass_rows.items()}},
              open(os.path.join(HERE, "..", "results", "r80_aut_types.json"), "w"), indent=1)
    print("wrote %s (%d lines)" % (OUT, len(out)))
    return targets, herm


if __name__ == "__main__":
    main()
