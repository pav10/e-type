#!/usr/bin/env python3
"""Automorphism types of prime order of the rank-64 prime-level theta-series targets; writes results/aut_types64.md and
results/r64_aut_types.json.

Modelled on scripts/r80_aut_types.py.  Uses the tests of scripts/aut_types.py (imported, not modified; its n = 72 / 92
outputs are therefore unchanged) with Lemma D for odd f switched on, as for n = 80, 92.  Targets:
results/theta_targets_map.json, rank 64, p = 5, 11, 13, 17, 19 (p = 2, 3, 7: no target, proved there), plus p = 23 if
results/r64_theta_n64_p23.json exists (computed for this file by `scripts/theta_targets.py one 64 23 fast`, unchanged).

Questions answered: which primes q can be orders of automorphisms of each target, in particular of the unique-theta
target (5; 32; 18, 18) (extremal 5-modular, kissing 21 281 280 000); Hermitian structures of rank <= 2 over cyclotomic
fields (phi(m) = 32 or 64) and the exact masses of their genera (p not dividing m: all patterns; p | m: rank 1 all
patterns a = c conj(c), rank 2 the sqrt(p)-modular genus only); the number of Hermitian classes in a rank-1 genus
(section 7: 2 h^- / Q, checked against the mass formula; the factor 2 seen on Q(zeta_55) is explained there).

Usage: python3 scripts/r64_aut_types.py        (one process; a few minutes)
"""
import sys, os, math, json, itertools
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import aut_types as at
from aut_types import (pari, Target, analyse, survivors, primes_for, order, fmt_list, target_family, fam_solvable, fam_row,
                       std_mass, hminus, Lval, p_patterns, l10, ubin, qbin, compact_types, nq_ranges, table92, why_class,
                       self_checks, eis_genus_check, MARGIN, TIES, D_ODD)

N = 64
OUT = os.path.join(HERE, "..", "results", "aut_types64.md")
OUTJ = os.path.join(HERE, "..", "results", "r64_aut_types.json")
MAP_JSON = os.path.join(HERE, "..", "results", "theta_targets_map.json")
EXTRA = {23: os.path.join(HERE, "..", "results", "r64_theta_n64_p23.json")}
FOCUS = "(5; 32; 18, 18)"
MASS_CUT = 5                                                   # list genera with mass < 10^MASS_CUT


def load_targets():
    d = json.load(open(MAP_JSON))
    levels = {}
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23):
        key = "%d,%d" % (N, p)
        if key in d["levels"]: levels[p] = d["levels"][key]
    for p, path in EXTRA.items():
        if os.path.exists(path): levels[p] = json.load(open(path))
    assert all(not levels[p]["targets"] for p in (2, 3, 7))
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


def ramified_info(mf, p):
    """p | mf: m1 = prime-to-p part; e, f, g of p in Q(zeta_mf); whether the primes over p are fixed by conjugation"""
    a = 0; m1 = mf
    while m1 % p == 0: m1 //= p; a += 1
    e = (p - 1) * p ** (a - 1)
    f = order(p, m1) if m1 > 2 else 1
    g = int(pari.eulerphi(m1)) // f
    selfconj = m1 <= 2 or any(pow(p, j, m1) == m1 - 1 for j in range(1, f + 1))
    return m1, e, f, g, selfconj


def is_prime_power(m): return len(pari.factor(m)[0]) == 1


def patterns_unram(m, rk, p, k):
    """Lemma P patterns for p not dividing m.  m not a prime power: K/K+ unramified at all finite primes, parity 0.
    m = 2^a (K/K+ ramified at 2): the symbol at the prime over 2 is not evaluated, so both parities are kept."""
    if not is_prime_power(m): return p_patterns(m, rk, p, k, par=0)
    assert not pari.isprime(m)
    f, g, sc, a = p_patterns(m, rk, p, k, par=0)
    if sc: a = a + p_patterns(m, rk, p, k, par=1)[3]
    return f, g, sc, a


def unimod_rank1_parity(m):
    """m not a prime power.  Returns (sum, terms): sum over primes l | m whose primes are fixed by complex conjugation (i.e. the
    primes of K+ over l are inert in K/K+) of g_l * v_l, v_l = a phi(l^a) - l^(a-1) the exponent of the different of Q(zeta_(l^a)),
    g_l the number of primes of K over l.  The rank-1 unimodular Hermitian genus over Q(zeta_m) is non-empty iff sum is even
    (section 7)."""
    assert not is_prime_power(m)
    tot = 0; terms = []
    for l in [int(x) for x in pari.factor(m)[0]]:
        a = 0; m1 = m
        while m1 % l == 0: m1 //= l; a += 1
        f = order(l, m1) if m1 > 2 else 1
        g = int(pari.eulerphi(m1)) // f
        sc = m1 <= 2 or any(pow(l, j, m1) == m1 - 1 for j in range(1, f + 1))
        v = a * int(pari.eulerphi(l ** a)) - l ** (a - 1)
        terms.append((l, a, g, v, sc))
        if sc: tot += g * v
    return tot, terms


def hasse_Q(m): return 1 if is_prime_power(m) else 2      # Washington, Cor. 4.13


def main():
    D_ODD[0] = True
    out = []; P = out.append
    P("# Types of automorphisms of prime order of the rank-64 prime-level targets"); P("")
    P("Generated entirely by `python3 scripts/r64_aut_types.py` (one process); do not edit by hand.  The tests are those of "
      "`scripts/aut_types.py` (imported unchanged), with Lemma D for odd f switched on as for ranks 80 and 92.  Method: G. Nebe, "
      "*Automorphisms of extremal unimodular lattices in dimension 72* (arXiv:1409.8473), §3, adapted to p-elementary lattices; lemmas "
      "and proofs in results/aut_types72.md (A, B, C, E, H, T) and results/aut_types92.md (0, D for odd f, T0 for families, P); nothing "
      "in them depends on n except the remark m m'/p ≥ n (here 64).  Lemma P is used only for m not a prime power; for m = 2^a "
      "(K/K⁺ ramified at 2) no parity condition is imposed.  **All exclusions are proofs**; surviving types are only not excluded. "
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
    assert std_mass(13, 2) == Fr(1, 312) + Fr(1, 676) and std_mass(7, 4) == Fr(1, 35280) + Fr(1, 57624)
    assert std_mass(5, 2) == Fr(1, 600) and std_mass(3, 4) == Fr(1, 155520)
    # h^- from the L-values against Washington's table (h = h^- h^+, h^+ = 1 for these m)
    WASH = {55: 10, 51: 5, 64: 17, 68: 8, 80: 5, 96: 9, 120: 4}
    HM_ALL = {m: hminus(m) for m in (85, 136, 160, 192, 204, 240)}
    hm = {m: hminus(m) for m in WASH}
    assert all(hm[m] == WASH[m] for m in WASH)
    P("  Also asserted: mass(ℤ[ζ₁₃], 2) = 1/312 + 1/676, mass(ℤ[ζ₇], 4) = 1/35280 + 1/57624, mass(ℤ[ζ₅], 2) = 1/600, "
      "mass(ℤ[ζ₃], 4) = 1/155520 (complete genera, as in the rank-72 script).  h⁻(m) = 2^(1−d)·|μ_K|·L_(K⁺)(0, χ)·(2 if m is not a prime "
      "power) from the exact L-values: " + ", ".join("h⁻(%d) = %s" % (m, hm[m]) for m in sorted(hm)) +
      " (compared with Washington's table of h⁻: " + ", ".join("%d" % WASH[m] for m in sorted(WASH)) + "; agreement: %s)." %
      ("all" if all(hm[m] == WASH[m] for m in WASH) else ", ".join("m = %d %s" % (m, "yes" if hm[m] == WASH[m] else "NO") for m in sorted(WASH))) +
      "  Not compared with a table: " + ", ".join("h⁻(%d) = %s" % kv for kv in sorted(HM_ALL.items())) + ".")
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
    P("## 1. The rank-64 targets"); P("")
    P("p = 2, 3, 7: no target (proved in results/theta_targets_map.md).  " +
      ", ".join("p = %d: %d" % kv for kv in sorted(nper.items()) if kv[1]) +
      " targets with k ≤ 32 (the rescaled duals (64 − k; m', m) have the same automorphism types, Lemma 0).  " +
      ("Level 23: results/r64_theta_n64_p23.json (results/r64_targets.md).  " if 23 in levels else "Level 23: not available. ") +
      "Required γ ≥ √64 = 8; best known γ in rank 64: 6.928 (results/theta_targets_map.md, 'Ne64 (table)')."); P("")
    P("Columns 'q = 5', 'q = 7': the n_q of the surviving types; 'q ≥ 11': all surviving types q-(n_q, n_1)-s; 'fpf': odd primes with a "
      "surviving fixed-point-free type (q − 1 | 64 forces q ∈ {3, 5, 17}).  q = 2, 3 survive with fixed points for every target."); P("")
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
    P("All targets with a unique theta series and the cheapest target of each level.  For q = 2, 3 only the surviving n_q are listed."); P("")
    short = uniq + [min((t for t in targets if t.p == p), key=reqg) for p in sorted(levels) if nper[p]]
    seen = set()
    for t in short:
        if t.short in seen: continue
        seen.add(t.short); table92(t, out)
    # ------------------------------------------------------------ 4. large primes
    P("## 4. Primes q ≥ 7"); P("")
    P("For each prime q ≥ 7 and each n_q: the targets admitting the type and the tests excluding it for the others (first failing test "
      "group)."); P("")
    P("| q | n_q | n_1 | targets admitting (s) | (p, k)×count | excluded by (number of targets) |"); P("|---|---|---|---|---|---|")
    big = {}; bigwhy = {}
    for q in [q for q in primes_for(N) if q >= 7]:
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
    surv_q = sorted(set(q for (q, nq), adm in big.items() if adm and q >= 11))
    P("**Primes q ≥ 11 surviving for some target:** %s." % (", ".join(map(str, surv_q)) or "none")); P("")
    for q in [q for q in primes_for(N) if q >= 11 and any(big[(q, nq)] for nq in range(1, N // (q - 1) + 1))] + [17]:
        lines = []
        for nq in range(1, N // (q - 1) + 1):
            adm = big[(q, nq)]
            if adm:
                lines.append("%d-(%d,%d): %d targets: %s" % (q, nq, N - (q - 1) * nq, len(adm), ", ".join(t.short + " s∈{%s}" % ",".join(map(str, ss)) for t, ss in adm[:40]) + (" …" if len(adm) > 40 else "")))
            else:
                lines.append("%d-(%d,%d): none (%s)" % (q, nq, N - (q - 1) * nq, ", ".join("%s: %d" % kv for kv in sorted(bigwhy[(q, nq)].items()))))
        P("**q = %d (φ = %d).**  " % (q, q - 1) + "; ".join(lines) + "."); P("")
        if q == 17 and len([l for l in out if l.startswith("**q = 17")]) > 1: out.pop(); out.pop()
    # ------------------------------------------------------------ 5. Hermitian rank <= 2
    P("## 5. Hermitian structures of rank ≤ 2 over cyclotomic fields"); P("")
    ms = [m for m in range(3, 3000) if m % 4 != 2 and int(pari.eulerphi(m)) in (32, 64)]
    assert ms == [51, 64, 68, 80, 85, 96, 120, 128, 136, 160, 192, 204, 240]
    P("A target L is a Hermitian ℤ[ζ_m]-lattice of rank r = 64/φ(m) iff it has an automorphism σ of order m (or 2m, m odd) with "
      "minimal polynomial Φ_m.  Fields (conductor m): φ(m) = 32: %s (rank 2); φ(m) = 64: %s (rank 1, ideal lattices).  "
      "Necessary: (a) some integral theta series of the family is ≡ 0 mod lcm(2, m) (T0); (b) every odd prime q | m has a surviving "
      "fixed-point-free type q-(64/(q−1), 0)-0 (σ^(m/q) acts without fixed points); (c) for p ∤ m the pattern condition (Lemmas C, D, P) "
      "on L^#/L ≅ ⊕ (O/𝔭)^(a_𝔭) of order p^k (for m = 64, 128 no parity condition)." % (", ".join(str(m) for m in ms if int(pari.eulerphi(m)) == 32),
                                                       ", ".join(str(m) for m in ms if int(pari.eulerphi(m)) == 64))); P("")
    P("| m | φ(m) | rank | std_mass(m, r) | pass T0 | + (b) | p ∤ m: pattern survivors (by level) | p ∣ m: survivors of (a), (b) (by level) | %s? |" % FOCUS); P("|---|---|---|---|---|---|---|---|---|")
    herm = {}
    bylev = lambda ts: ", ".join("p = %d: %d" % (p, sum(1 for t in ts if t.p == p)) for p in sorted(set(t.p for t in ts))) or "–"
    focus = set(t.short for t in short)
    for m in ms:
        rk = N // int(pari.eulerphi(m)); M = m * (2 if m % 2 else 1)
        passT = [t for t in targets if fam_solvable(t.fam, M)]
        oddq = [q for q in primes_for(m) if q > 2 and m % q == 0]
        passF = [t for t in passT if all(any(x[0] == q and x[1] == N // (q - 1) and x[2] == 0 for x in t.sv) for q in oddq)]
        unram, ram = [], []
        for t in passF:
            if m % t.p:
                pats = patterns_unram(m, rk, t.p, t.k)
                if pats[3]: unram.append((t, pats))
            else:
                ram.append(t)
        herm[m] = (rk, passT, passF, unram, ram)
        inF = "unramified" if any(t.short == FOCUS for t, _ in unram) else "5 ramified" if any(t.short == FOCUS for t in ram) else \
              ("no (fails %s)" % ("T0" if not any(t.short == FOCUS for t in passT) else "(b)" if not any(t.short == FOCUS for t in passF) else "(c)"))
        P("| %d | %d | %d | 10^%.2f%s | %d | %d | %s | %s | %s |" % (m, int(pari.eulerphi(m)), rk, l10(std_mass(m, rk)), " (base)" if is_prime_power(m) else "",
          len(passT), len(passF), bylev([t for t, _ in unram]), bylev(ram), inF))
    P("")
    P("For m = 64, 128 (K/K⁺ ramified at 2) 'std_mass' is only the base mass (the local factor at the prime over 2 is not computed); "
      "it is marked '(base)' and such genera are listed separately below.")
    P("")
    # masses for the unramified survivors
    P("### Masses, p ∤ m"); P("")
    P("Mass of the genus (one genus per pattern (a_𝔭)) = standard mass × local factor at p (Gaussian binomials for split pairs, unitary "
      "analogues for primes inert over K⁺); the standard mass 2^(1 − r φ(m)/2) Π_(j ≤ r) |L_(K⁺)(1 − j, χ^j)| uses exact L-values "
      "(scripts/aut_types.py; checked on complete genera).  Number of classes ≥ mass·lcm(2, m) (Aut ⊇ μ_lcm(2,m)): an estimate, marked ≈.  "
      "Rank 1: the unitary group of every lattice is μ_K, so mass·|μ_K| is the exact number of Hermitian classes (section 7)."); P("")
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
            for pat, lam in pats:
                if l10(sm * lam) < MASS_CUT: small.append((t.short, m, rk, "p unramified, pattern %s" % (pat,), sm * lam, is_prime_power(m)))
            P("| %s | %d | %d | f = %d, %s | %s | 10^%.2f%s | 10^%.2f | 10^%.2f | 10^%.1f |" % (t.short, m, rk, f,
              "%d inert over K⁺ (norm %d^%d)" % (g, t.p, f // 2) if sc else "%d conjugate pair(s)" % g,
              "; ".join(str(x[0]) for x in pats[:6]) + (" …(%d)" % len(pats) if len(pats) > 6 else ""), l10(sm), " (base)" if is_prime_power(m) else "",
              l10(mn), l10(tot), est))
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
          "the genus has mass std_mass(m, 1) and exactly std_mass(m, 1)·|μ_K| = h⁻(m) Hermitian classes (section 7).  For the 5-modular "
          "target (k = 32, p = 5) with 𝔞 = (√5): L = (J, b_(βa₀)) with M = (J, b_(a₀)) even unimodular and β = 2 − ζ₅ − ζ₅⁻¹ totally "
          "positive.  **Rank 2:** only the √p-modular genus (L^# = (√p)⁻¹L, equivalent to the unimodular genus by scaling) is evaluated; "
          "other local types at 𝔓 | p are not."); P("")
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
                ccpats = [c for c in pats if not sc or all(x % 2 == 0 for x in c)]
                ram_mass[(t.short, m)] = dict(rank=1, patterns=[list(c) for c in pats], cc_patterns=[list(c) for c in ccpats], mass=str(sm),
                                              classes=str(sm * w), sqrtp_forced=forced, e=e, f=f, g=g, selfconj=sc)
                for c in ccpats:
                    if l10(sm) < MASS_CUT: small.append((t.short, m, 1, "p ramified, 𝔞 exponents %s%s" % (c, " = (√%d)" % t.p if all(2 * x == e for x in c) else ""), sm, False))
                P("| %s | %d | 1 | g = %d, e = %d | %d | %s | %s%s | %s ≈ 10^%.2f%s | %s |" % (t.short, m, g, e, f, "yes" if sc else "no", pat_s,
                  " (forced: 𝔞 = (√%d))" % t.p if forced else "", sm, l10(sm), "" if allcc else " (𝔠𝔠̄ patterns only)", sm * w))
            else:
                ok5 = (2 * t.k == rk * int(pari.eulerphi(m)))
                ram_mass[(t.short, m)] = dict(rank=2, sqrtp_genus=ok5, mass=str(sm) if ok5 else None)
                if ok5 and l10(sm) < MASS_CUT: small.append((t.short, m, 2, "p ramified, √p-modular genus", sm, False))
                P("| %s | %d | 2 | g = %d, e = %d | %d | %s | – | %s | – |" % (t.short, m, g, e, f, "yes" if sc else "no",
                  "√p-modular genus: 10^%.2f; other local types not computed" % l10(sm) if ok5 else "√p-modular genus impossible (2k ≠ 64); local factor not computed"))
    P("")
    # ------------------------------------------------------------ 6. focus target
    t5 = next(t for t in targets if t.short == FOCUS)
    P("## 6. The extremal 5-modular target %s" % FOCUS); P("")
    sv5 = t5.sv
    P("Unique theta series; gcd of all coefficients a_j, b_j (j ≥ 1) = %d = %s, so T0 (fixed-point-free σ of odd prime order q) can pass only "
      "for q ∈ {3, 5, 17}, and an element of order m with characteristic polynomial a power of Φ_m needs lcm(2, m) | %d." % (t5.gcd,
      str(pari.factor(t5.gcd)).replace("Mat", ""), t5.gcd)); P("")
    P("Surviving prime orders: %s.  Types with q ≥ 7: %s.  Fixed-point-free types: %s." % (
        ", ".join(str(q) for q in primes_for(N) if any(x[0] == q for x in sv5)),
        compact_types(sv5, [q for q in primes_for(N) if q >= 7]) or "none",
        ", ".join("%d-(%d,0)-0" % (q, nq) for (q, nq, n1, s) in sorted(set(sv5)) if n1 == 0) or "none"))
    P("")
    an7 = {q: analyse(t5, q) for q in primes_for(N) if q >= 7}
    P("Excluded q ≥ 7, by n_q (reason): " + "; ".join("q = %d: %s" % (q, ", ".join("%d: %s" % (nq, dd["why"]) for (nq, n1), dd in sorted(an.items()) if not dd["ok"]))
      for q, an in an7.items()) + "."); P("")
    P("Hermitian structures of rank ≤ 2 for this target: %s." % ("; ".join(
        "m = %d (rank %d, %s)" % (m, herm[m][0], "unramified" if any(t is t5 for t, _ in herm[m][3]) else "5 ramified")
        for m in ms if any(t is t5 for t, _ in herm[m][3]) or any(t is t5 for t in herm[m][4])) or "none"))
    P("")
    P("| m | rank | 5 in ℚ(ζ_m) | genera (patterns) | mass of each genus | status |"); P("|---|---|---|---|---|---|")
    for m in ms:
        key = (FOCUS, m)
        if key in mass_rows:
            sm, pats, tot = mass_rows[key]
            P("| %d | %d | unramified | %d: %s | %s | %s |" % (m, herm[m][0], len(pats), "; ".join(str(pp[0]) for pp in pats[:8]) + (" …" if len(pats) > 8 else ""),
              ", ".join("10^%.2f" % l10(sm * Fr(l)) for _, l in pats[:8]) + (" …" if len(pats) > 8 else ""),
              ("mass < 10^%d" % MASS_CUT if l10(sm * min(Fr(l) for _, l in pats)) < MASS_CUT else "not enumerable") + (" (base mass; local factor at 2 not computed)" if is_prime_power(m) else "")))
        elif key in ram_mass:
            v = ram_mass[key]
            if v["rank"] == 1:
                P("| %d | 1 | ramified (e = %d, f = %d, g = %d) | %d %s | %s ≈ %.0f | %s |" % (m, v["e"], v["f"], v["g"], len(v["patterns"]),
                  "(𝔞 = (√5) forced)" if v["sqrtp_forced"] else "(c = %s)" % v["patterns"],
                  v["mass"], float(Fr(v["mass"])), "%s Hermitian classes per genus (= h⁻(%d)) if non-empty" % (v["classes"], m)))
            else:
                P("| %d | 2 | ramified | √5-modular genus (other local types not computed) | %s ≈ 10^%.2f | %s |" % (m, v["mass"], l10(Fr(v["mass"])),
                  "mass < 10^%d" % MASS_CUT if l10(Fr(v["mass"])) < MASS_CUT else "not enumerable"))
        else:
            rk, passT, passF, unram, ram = herm[m]
            P("| %d | %d | – | – | – | excluded: %s |" % (m, rk, "T0 (lcm(2, m) ∤ %d)" % t5.gcd if t5 not in passT else
              "(b): no fixed-point-free type for some odd q | m" if t5 not in passF else "(c): no admissible pattern at 5"))
    P("")
    # ------------------------------------------------------------ 7. class numbers of rank-1 genera
    P("## 7. Number of Hermitian classes in a rank-1 genus (the factor 2 on ℚ(ζ₅₅))"); P("")
    P("""K = ℚ(ζ_m) (m not a prime power), K⁺ its real subfield of degree d, h = h⁺h⁻, U = O_K^×, U⁺ = O_(K⁺)^×, U⁺_(≫0) its totally
positive units, Q = [U : μ_K U⁺] = 2 (Hasse unit index; Washington Cor. 4.13), h⁺_nar the narrow class number of K⁺.
A unimodular rank-1 Hermitian lattice is (J, a x ȳ) with a ∈ K⁺ totally positive and J J̄ a = 𝔇⁻¹ (𝔇 = 𝔇_(K⁺)O_K, as K/K⁺ is
unramified at all finite primes); (J, a) ≅ (λJ, a/N(λ)), λ ∈ K^×.  Since K/K⁺ is unramified at all finite primes, all such lattices
lie in one genus (locally there is one unimodular rank-1 Hermitian lattice at every finite place), and the unitary group of each is μ_K.

**Proposition.** The genus is empty or has exactly 2h⁻/Q = h⁻ classes, i.e. mass·|μ_K| = h⁻/|μ_K|·|μ_K|: the mass formula is right.

*Proof.* Classes ↔ pairs ([J], a mod N(U)) with J ∈ Cl(K) such that N_(K/K⁺)(J)𝔇_(K⁺) is narrowly principal and a running over a
coset of U⁺_(≫0) modulo the norms N(U) of the stabiliser U of J.  (i) By class field theory, N(Cl(K)) ⊆ Cl⁺_nar(K⁺) has index
[K ∩ H⁺_nar : K⁺] = 2 (K ⊆ H⁺_nar since K/K⁺ is unramified at all finite primes), so the number of admissible [J] is 0 or
|ker N| = h/(h⁺_nar/2) = 2h⁻h⁺/h⁺_nar.  (ii) h⁺_nar = h⁺·[U⁺_(≫0) : U⁺²].  (iii) N(U) ⊇ U⁺² with [N(U) : U⁺²] = Q
(N(ζu) = u²; and if Q = 2, N(ε) ∉ U⁺² for ε ∉ μU⁺, since N(ε) = u² gives ε/u ∈ μ).  So the a give [U⁺_(≫0) : U⁺²]/Q choices and
the number of classes is 2h⁻h⁺/h⁺_nar · h⁺_nar/(h⁺Q) = 2h⁻/Q.  ∎

**ℚ(ζ₅₅) (computed, results/r64_z55_count.json, `scripts/r64_z55_count.py 55 165`).** h⁻ = 10, h⁺ = 1, h⁺_nar = 4, so
[U⁺_(≫0) : U⁺²] = 4, Q = 2 (N(1 − ζ₅₅) = 2 − ζ − ζ⁻¹ is not a square in K⁺): 2h/h⁺_nar = 5 classes [J] carry a form, with
[U⁺_(≫0) : N(U)] = 2 forms each: **10 = h⁻(55) Hermitian classes**, as the mass formula says.  The direct enumeration reported 4 a₀
per class, which is [U⁺_(≫0) : U⁺²], not [U⁺_(≫0) : N(U)]: it counts a₀ modulo squares only, so every class appears twice, (J, a₀)
and (J, a₀·N(ε)), isometric via x ↦ εx for the unit ε = 1 − ζ (εJ = J).  5·4 = 20 is exactly the number found.  The missing factor
is therefore not a class-group or unit-index factor of the genus: the mass formula is right and the enumeration is a 2-to-1 cover.
(Likely cause, not checked: in the quotient by N(ε) the scripts r80_z165_enum2.py / r64_ideal_enum.py give the exponent of −1 in
the expression of N(ε) through the real units the value 0, so the sign class of N(ε) can be wrong and the quotient is skipped.)
m = 165 (PLAN 8.36): the same numbers (h⁺_nar = 4, Q = 2, 2 forms per class, 92620 = h⁻ classes); the '4 forms per class' there
are again modulo squares, so the 3056 lattices contain each Hermitian class twice — completeness (a superset) is unaffected.""")
    P("")
    P("""**Non-emptiness (proof).**  By (i), the genus is non-empty iff the class of 𝔇_(K⁺) lies in N(Cl(K)) ⊆ Cl⁺_nar(K⁺), i.e. iff its
Artin symbol in Gal(K/K⁺) is trivial (the kernel of the Artin map Cl⁺_nar(K⁺) → Gal(K/K⁺) is N(Cl(K)), K/K⁺ being unramified at all
finite primes).  The Artin symbol of a prime 𝔮 of K⁺ is trivial iff 𝔮 splits in K.  The primes of 𝔇_(K⁺) lie over the l | m; since
𝔇_K = 𝔇_(K⁺)O_K, v_𝔮(𝔇_(K⁺)) = v_𝔏(𝔇_K) = a·φ(l^a) − l^(a−1) (the different exponent of ℚ(ζ_(l^a)), l^a ∥ m), and the primes over l
are inert in K/K⁺ iff they are fixed by conjugation, i.e. iff −1 ∈ ⟨l⟩ ⊆ (ℤ/m_l)^×, m_l = m/l^a.  **So the genus is non-empty iff
Σ g_l·(a·φ(l^a) − l^(a−1)) over those l is even** (g_l = number of primes over l).  No class group is needed.""")
    P("")
    rowsN = []
    for mm in (55, 165, 85, 136, 160, 192, 204, 240):
        tot, terms = unimod_rank1_parity(mm)
        rowsN.append((mm, tot, terms))
    assert all(tot % 2 == 0 for mm, tot, _ in rowsN if mm in (55, 165))     # lattices were found there (PLAN 8.36)
    # an even unimodular Z-lattice of rank phi(m) needs 8 | phi(m): the criterion must say 'empty' whenever phi(m) = 4 mod 8
    chk4 = [mm for mm in range(6, 1000) if mm % 4 != 2 and not is_prime_power(mm) and int(pari.eulerphi(mm)) % 8 == 4]
    assert all(unimod_rank1_parity(mm)[0] % 2 == 1 for mm in chk4)
    chk8 = [15, 20, 24, 60]                                               # E8 / Barnes-Wall-type ideal lattices: non-empty
    assert all(unimod_rank1_parity(mm)[0] % 2 == 0 for mm in chk8)
    P("| m | l: (a, g_l, v_l, primes over l inert in K/K⁺?) | sum | rank-1 unimodular genus |"); P("|---|---|---|---|")
    for mm, tot, terms in rowsN:
        P("| %d | %s | %d | %s |" % (mm, "; ".join("%d: (%d, %d, %d, %s)" % (l, a, g, v, "yes" if sc else "no") for l, a, g, v, sc in terms), tot,
          "non-empty" if tot % 2 == 0 else "**empty**"))
    P("")
    P("Checks (asserted): m = 55 and m = 165, where unimodular ideal lattices were found by enumeration, and m = 15, 20, 24, 60 (E8 has "
      "automorphisms with characteristic polynomial Φ15, Φ20, Φ24; E8 ⊗ ℤ[i] = E8 ⊥ E8 one with Φ60) come out non-empty; all %d non-prime-power "
      "m < 1000 with φ(m) ≡ 4 mod 8 (no even unimodular lattice of that rank exists) come out empty.  Observation (computed, not used): for "
      "every non-prime-power m < 1000 with m ≢ 2 mod 4 the criterion is equivalent to 8 | φ(m): %s." % (len(chk4),
      "yes" if all((unimod_rank1_parity(mm)[0] % 2 == 0) == (int(pari.eulerphi(mm)) % 8 == 0) for mm in range(6, 1000) if mm % 4 != 2 and not is_prime_power(mm)) else "NO"))
    P("Hence every rank-1 "
      "genus with 𝔞 = 𝔠𝔠̄ (L ↦ 𝔠⁻¹L) over these fields is non-empty, with exactly h⁻(m) Hermitian classes.")
    zc = os.path.join(HERE, "..", "results", "r64_z55_count.json")
    if os.path.exists(zc):
        z = json.load(open(zc)); P(""); P("Numerical check (results/r64_z55_count.json): " + z.get("summary", json.dumps(z)))
    P("")
    # ------------------------------------------------------------ summary
    P("## Summary"); P("")
    P("* %d targets (%s; k ≤ 32)." % (len(targets), ", ".join("p = %d: %d" % kv for kv in sorted(nper.items()) if kv[1])))
    P("* **Primes q ≥ 11 that can divide |Aut L| for some target: %s.  Every other prime 11 ≤ q ≤ 61 is impossible for every target (proof).**" % (", ".join(map(str, surv_q)) or "none"))
    for q in [7] + surv_q:
        P("* q = %d: " % q + "; ".join("%d-(%d,%d): %d targets%s" % (q, nq, N - (q - 1) * nq, len(big[(q, nq)]),
          " (%s)" % ", ".join(t.short for t, _ in big[(q, nq)][:8]) + (" …" if len(big[(q, nq)]) > 8 else "") if big[(q, nq)] else "")
          for nq in range(1, N // (q - 1) + 1) if big[(q, nq)]) + ".")
    t5sv = sorted(set((q, nq, n1, s) for (q, nq, n1, s) in t5.sv if q >= 7))
    P("* %s: prime orders %s; types with q ≥ 7: %s." % (FOCUS, ", ".join(str(q) for q in primes_for(N) if any(x[0] == q for x in sv5)),
      ", ".join("%d-(%d,%d)-%d" % x for x in t5sv) or "none"))
    P("")
    P("## Genera of Hermitian rank ≤ 2 with mass < 10^%d" % MASS_CUT); P("")
    P("One genus per pattern 𝔞 (L^#/L ≅ O/𝔞).  Rank 1: the mass is h⁻(m)/|μ_K| for every pattern, and mass·|μ_K| = h⁻(m) is the exact "
      "number of Hermitian classes of a non-empty genus (section 7); for 𝔞 = 𝔠𝔠̄ (every pattern at conjugate pairs; at primes fixed by "
      "conjugation even exponents) the genus is in bijection with the even unimodular genus (L ↦ 𝔠⁻¹L), which is non-empty for every "
      "m listed here except possibly 128 (section 7, proof).  For p ramified only the 𝔠𝔠̄ patterns are listed (others: mass not computed).  Galois "
      "conjugation permutes the patterns (and maps a genus onto a genus of ℤ-isometric lattices): 'orbits' = number of patterns up to "
      "Gal(ℚ(ζ_m)/ℚ).  'base' = m a power of 2 (local factor at 2 not included).  No rank-2 genus of any target has mass < 10^%d "
      "(rank-2 rows would be marked)." % MASS_CUT); P("")
    P("| m | rank | mass | ≈ | Hermitian classes per genus | targets: number of patterns (Galois orbits) [p ramified: *] |"); P("|---|---|---|---|---|---|")
    grp = {}
    for (ts, m, rk, desc, mv, base) in small: grp.setdefault((m, rk, str(mv), base), {}).setdefault(ts, []).append(desc)
    def orbits(m, p, pats, ram):
        """number of orbits of the patterns under Gal(Q(zeta_m)/Q) = (Z/m)^*, acting on the primes over p (resp. the conjugate
        pairs) through the regular action of (Z/m1)^*/H, H = <p> (primes fixed by conjugation) or <p, -1>; the pattern set is
        closed under all permutations of the positions, so the labelling of positions by cosets is immaterial"""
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
        assert all(len(pt) == len(cos) for pt in pats), (m, p, len(cos))
        seen = set(); no = 0
        for pt in pats:
            if pt in seen: continue
            no += 1
            for u in units:
                img = [0] * len(cos)
                for i in range(len(cos)): img[idx[(u * rep[i]) % m1]] = pt[i]
                seen.add(tuple(img))
        return no
    t_by = {t.short: t for t in targets}
    for (m, rk, mv, base), dct in sorted(grp.items(), key=lambda kv: (kv[0][0], Fr(kv[0][2]))):
        w = m * (2 if m % 2 else 1)
        cells = []
        for ts in sorted(dct, key=lambda x: (x != FOCUS, x)):
            t = t_by[ts]
            if (ts, m) in mass_rows: pats = [tuple(pp[0]) for pp in mass_rows[(ts, m)][1]]; ram = False
            else: pats = [tuple(c) for c in ram_mass[(ts, m)]["cc_patterns"]]; ram = True
            try: no = orbits(m, t.p, pats, ram)
            except AssertionError: no = None
            cells.append("%s%s: %d (%s)" % ("**%s**" % ts if ts == FOCUS else ts, "*" if ram else "", len(pats), no if no is not None else "?"))
        P("| %d | %d | %s%s | %.4g | %s%s | %d targets: %s |" % (m, rk, mv, " (base)" if base else "", float(Fr(mv)), "" if rk == 1 else "≳ ", Fr(mv) * w, len(dct),
          "; ".join(cells)))
        assert rk == 1
    P("")
    focus_small = sorted(set((m, rk) for (ts, m, rk, desc, mv, base) in small if ts == FOCUS))
    P("**For %s: genera with mass < 10^%d exist exactly for m ∈ {%s}, all of rank 1 (ideal lattices).**  "
      "Rank 2 for this target: unramified m = 51, 64, 68, 96 have masses ≥ 10^8.18 (all patterns computed; m = 64 base mass); for m = 80, 120 "
      "(5 ramified) the √5-modular genus has masses 10^7.54 and 10^5.74, and every other genus has larger mass, because the primes over 5 "
      "are %s (so the local unitary group there is GL₂ and every lattice stabiliser lies in a hyperspecial one; the √5-modular stabiliser "
      "is hyperspecial)." % (FOCUS, MASS_CUT, ", ".join("%d (rank %d)" % x for x in focus_small) or "none",
      "split in K/K⁺ for both m" if all(not ramified_info(mm, 5)[4] for mm in (80, 120)) else "NOT all split (argument does not apply)"))
    text = "\n".join(out)
    with open(OUT, "w") as fh: fh.write(text + "\n")
    json.dump({"ramified_masses": {"%s|%d" % k: v for k, v in ram_mass.items()}, "targets": len(targets), "levels": sorted(levels),
               "surviving_q_ge_11": surv_q,
               "focus": dict(target=FOCUS, gcd=t5.gcd, types_q_ge_7=[list(x) for x in t5sv]),
               "herm": {str(m): dict(rank=v[0], passT=[t.short for t in v[1]], passF=[t.short for t in v[2]],
                                     unram=[t.short for t, _ in v[3]], ram=[t.short for t in v[4]]) for m, v in herm.items()},
               "small_genera": [dict(m=m, rank=rk, mass=str(mv), base_only=base, targets={ts: len(v) for ts, v in dct.items()})
                                for (m, rk, mv, base), dct in sorted(grp.items())],
               "masses": {"%s|%d" % k: dict(std=str(v[0]), n_patterns=len(v[1]), patterns_first10=[[list(a), str(b)] for a, b in v[1][:10]],
                                            total=str(v[2])) for k, v in mass_rows.items()}},
              open(OUTJ, "w"), indent=1)
    print("wrote %s (%d lines)" % (OUT, len(out)))
    return targets, herm


if __name__ == "__main__":
    main()
