# Literature check: rank-72 lattices with large symmetry and bounds for min(L)·min(L*)

Date: 2026-12-24. Target: a rank-72 lattice with min(L)·min(L*) ≥ 72; best known is Nebe's Γ72 with 64.

Evidence labels used throughout:

- **[READ]** read in the source (arXiv PDF fetched and read with pdftotext).
- **[SNIPPET]** seen only in a web-search snippet; the page itself was not reachable.
- **[MEMORY]** from my own memory or my own reasoning, unverified.
- **[OWN-COMP]** a small computation I ran for this note (script described in section 3).

Convention: min(L) is the minimal norm (x,x); γ'(L)² = min(L)·min(L*). An N-modular lattice of minimum m has min·min* = m²/N.

## Short answers

1. No source read here gives the minima of the SL2(37) lattices of rank 72. The J. Algebra 1998 paper could not be accessed. Nebe's 2014 paper does not exclude an extremal lattice with an automorphism of order 37 (type 37-(2,0)-0), and it does exclude order 71.
2. Exactly one of the nine Hermitian Z[(1+√−7)/2]-structures of the Leech lattice gives minimum 8 (the SL2(25) structure); the other eight give minimum 6. This agrees with the computation "some give 6, one gives 8".
3. No rank-72 lattice with min·min* > 64 was found in the literature. The known non-unimodular family (Nebe's golden-lattice family) stays strictly below 64. Among modular lattices of levels 2, 3, 5, 6, 7, only an extremal 5-modular lattice (min 20, product 80) or a 7-modular lattice of min 24 (product 82.3) would reach 72; neither is known, and neither is excluded by coefficient positivity.
4. No dedicated upper bound for γ'_72 was found. The generic bound γ' ≤ γ gives min·min* < 89.95 in rank 72, so 72 is not excluded.
5. Recent arXiv work (2026) gives extremal even unimodular lattices of rank 88, new exclusions for extremal modular lattices at levels 7–15, and Bergé–Martinet tables through rank 48 only. Nothing new in rank 72.

## 1. Nebe, "Some cyclo-quaternionic lattices", J. Algebra 199 (1998) 472–498

**Not accessed.** It is not on arXiv, and ScienceDirect, MaRDI and Nebe's home page are unreachable from this machine.

- [SNIPPET] Abstract content: the paper describes the faithful lattices of rank 2(p−1) of the groups SL2(p), investigates them and related lattices by computer for small primes p, and constructs a new extremal even unimodular lattice of rank 48 (P48n). DOI 10.1006/jabr.1997.7163.
- [READ] Citations of the paper in later work:
  - arXiv:1203.2755 §3.6: P48n is "constructed in [13, Theorem 5.3]" with a Z[ϑ]-structure with automorphism group "SL2(13).2 ⊗ SL2(5)".
  - arXiv:1203.2755 §3.7: "There is one extremal even unimodular lattice L of dimension 64 constructed in [13, p. 496] of which the extremality is proven in [14, Proposition 4.2]. The subgroup G := SL2(17) ⊗ SL2(5) of the automorphism group of L has endomorphism ring Z[(1+√17)/2, ϑ]".
- [SNIPPET] The Catalogue of Lattices has entries citing this paper for rank 36: L_36,4 with minimal norm 10 and group (SL2(19) ∘ SL2(3)).2, and L_36,4sup1 with minimal norm 6.
- [MEMORY] For p ≡ 1 mod 4 the rational representation of degree 2(p−1) comes from the two faithful characters of degree (p−1)/2 (character field Q(√p), real Schur index 2). For p = 37 this gives rank 72 with endomorphism algebra the quaternion algebra over Q(√37) ramified at the two infinite places. An element of order 37 then has type 37-(2,0)-0. I do not remember the number of classes, determinants or minima for p = 37 and do not state them.

Later statements about orders 37 and 71 in rank 72, all [READ] in Nebe, "Automorphisms of extremal unimodular lattices in dimension 72", arXiv:1409.8473:

- Order 71 is excluded. Proof of Theorem 3.3: "It remains to consider the case m = 3, so p = 71. This case has been already treated by Skoruppa [23]. Then Z is an ideal lattice in Q[ζ71] of determinant 71 and minimum 8. With Magma we checked that all such ideal lattices have minimum ≤ 6." Reference [23] is N.-P. Skoruppa, "The Rubens-project 72", preprint 2007/2013 (not accessed). So no extremal even unimodular rank-72 lattice has an automorphism of order 71; in particular an SL2(71)-invariant even unimodular lattice of rank 72 has minimum ≤ 6.
- Order 37 is not excluded. Theorem 3.4: for an extremal Γ of dimension 72 and σ of prime order p, "either p ∈ {37, 19, 13, 7} and the minimal polynomial of σ is irreducible (so σ has type p − (72/(p − 1), 0) − 0) or p ≤ 5". The proof only records "p = 37: By Theorem 3.3 we obtain that z = 2." The classification theorems of that paper (4.5 and 5.3) need an irreducible factor of degree > 36, so they do not cover Φ37 of degree 36. The paper says nothing more about SL2(37).
- Corollary 3.5: "If p² divides |Aut(Γ)| then p ≤ 5."

## 2. Γ72 and follow-ups

### Nebe, "An even unimodular 72-dimensional lattice of minimum 8", arXiv:1008.2862 [READ]

- Construction: Γ_i = Pb ⊗_{Z[α]} P_i, with α² − α + 2 = 0, Pb the Barnes lattice (Aut_{Z[α]}(Pb) ≅ ±PSL2(7)), and P_i one of the Hermitian structures of the Leech lattice. "there are exactly nine such Z[α] structures (P_i, h) (1 ≤ i ≤ 9)" (Hentschel's thesis, by Kneser neighbours and the mass formula).
- Table 1, number of norm-6 vectors in Γ_i:

| i | Aut_{Z[α]}(P_i) | order | norm-6 vectors |
|---|---|---|---|
| 1 | SL2(25) | 2⁴·3·5²·13 | 0 |
| 2 | 2.A6 × D8 | 2⁷·3²·5 | 2·20,160 |
| 3 | SL2(13).2 | 2⁴·3·7·13 | 2·52,416 |
| 4 | (SL2(5) × A5).2 | 2⁶·3²·5² | 2·100,800 |
| 5 | (SL2(5) × A5).2 | 2⁶·3²·5² | 2·100,800 |
| 6 | soluble | 2⁹·3³ | 2·177,408 |
| 7 | ±PSL2(7) × (C7:C3) | 2⁴·3²·7² | 2·306,432 |
| 8 | PSL2(7) × 2.A7 | 2⁷·3³·5·7² | 2·504,000 |
| 9 | 2.J2.2 | 2⁹·3³·5²·7 | 2·1,209,600 |

- So exactly one structure (SL2(25)) gives minimum 8 and eight give minimum 6. Only structures 1 and 3 have group order divisible by 13, so these are the ones that can arise from ideals of Q(ζ13, √−7).
- Theorem 2.3: "The lattice Γ is an extremal even unimodular lattice of dimension 72. Its automorphism group Aut(Γ) contains the subgroup U := (PSL2(7) × SL2(25)) : 2."
- Remark 2.5: "Since Aut(Γ) contains an element of order 91 the lattice Γ is an ideal lattice in the cyclotomic field Q[exp(2πi/91)]".
- Remark 2.8 (quoting Griess, Theorem 4.10): for polarisations with M ≅ N ≅ Leech, "L(M, N, 3) has minimum 6 or 8."
- Theorem 3.5: kissing number 6,218,175,600, with the minimal vectors described by types (8,0,0), (4,4,0), (3,3,2), (4,2,2).
- Remark 4.2: the polarisations from pairs of fourvolutions f, g with fg of odd prime order p ∈ {3, 5, 7, 13} (Griess's proposal) all fail: "All six lattices L(Λ(f − 1), Λ(g − 1), 3) contain vectors of norm 6."

### Coulangeon–Nebe, "The unreasonable effectiveness of the tensor product", arXiv:1201.1832 [READ]

- Theorem 5.3: "The minimum of the Hermitian lattices R_i is either 3 or 4. The number of vectors of norm 3 in R_i is equal to the representation number of P_i for the sublattice Pb. In particular min(R_i) = 4 if and only if the Hermitian Leech lattice P_i does not contain a sublattice isomorphic to Pb."
- Corollary 5.4: "Let P1 denote the Hermitian Leech lattice with automorphism group SL2(25) ... Then min(P1 ⊗ Pb) = 4. For the other eight Hermitian Leech lattices P_i the minimum is min(P_i ⊗ Pb) = 3 (i = 2, . . . , 9)."
- This gives a fast test for any Hermitian Z[α]-Leech structure: it yields minimum 8 exactly when it contains no copy of Pb.
- Corollary 2.3 (over Z): "If rank L ≤ 43 or rank M ≤ 43, then L ⊗ M is not perfect".

### Automorphism group and uniqueness results [READ]

- Nebe, arXiv:1212.0865, Theorem 6.2: "Let Γ be the extremal even unimodular 72-dimensional lattice constructed in [22]. Then Aut(Γ) ≅ (SL2(25) × PSL2(7)) : 2." The order is 2⁸·3²·5²·7·13 = 5,241,600 (arXiv:1409.8473, Remark 3.7).
- Nebe, arXiv:1409.8473, Theorem 4.5: if an extremal L has an automorphism with irreducible characteristic polynomial, "the order of σ is 91 or 182 and L = (I, b_α) ≅ Γ72 for all six ideal classes [I] ∈ Cl(Q[ζ91]) of order 7 and a unique α modulo N(Z[ζ91]*)". All ten fields Q(ζm) with φ(m) = 72 were searched (m = 91, 95, 111, 117, 135, 148, 152, 216, 228, 252).
- Same paper, Theorem 5.3: "Let Γ be an extremal even unimodular lattice of dimension 72 and assume that there is some large automorphism σ ∈ Aut(Γ). Then the order of σ is either 91, 182 or 168 and Γ = Γ72."
- Nebe, arXiv:1910.06587 (2019), table in §2.3: number of known extremal even unimodular lattices in dimension 72 is "≥ 1". Sakamoto, arXiv:2609.15633 (Sept 2026), still describes Γ72 as the rank-72 example. So no second extremal rank-72 lattice is reported.

### Other follow-ups

- Nebe–Parker, "On extremal even unimodular 72-dimensional lattices", Math. Comp. 83 (2014) 1489–1494. **Full text not accessed.** [SNIPPET] Abstract: "By computer search we show that the lattice Γ of Nebe (2012) is the unique extremal even unimodular 72-dimensional lattices that can be constructed as proposed by Griess (2010)."
- Griess, "Rank 72 high minimum norm lattices", arXiv:0910.2055 [READ abstract and Theorem 4.10]. Abstract: "Their minimum norms lie in {4, 6, 8}. Norms 4 and 6 do occur." Theorem 4.10: for M ≅ N ≅ Leech, "the minimum norm of L is 6 if and only if there exists a super offender. Otherwise, the minimum norm is 8."
- Nebe, "A fourth extremal even unimodular lattice of dimension 48", arXiv:1312.3780 [READ abstract only]: a unique extremal rank-48 lattice with an automorphism of type 5-(8,16)-8. Rank 48 only.
- Coulangeon–Nebe, "Slopes of Euclidean lattices, tensor product and group actions", arXiv:1806.04984 [READ abstract only]: about the minimal slope of L ⊗ M under multiplicity-free group actions. It does not treat min(L)·min(L*) or rank 72.
- Harada–Miezaki, arXiv:1108.4262 [READ abstract]: an optimal odd unimodular lattice in dimension 72 exists, built from Γ72.
- Kominers, arXiv:2606.08733 (June 2026) [READ abstract]: the degree-2 Siegel theta series of an extremal lattice of rank 48, 72, 96 is determined by extremality.

## 3. Dense non-unimodular lattices in dimension 72

### Known family: Nebe, "Golden lattices", arXiv:1203.2755 [READ]

- §3.8: Γ72 carries a Z[ϑ]-structure (ϑ the golden ratio, from an element of order 5 in SL2(25)), "which defines a golden lattice of rank 36 whose automorphism group contains U × PSL2(7)", U = (C5 × C5) : C4.
- Example 2.6, weight 18: ν(f − 1) = (4, 8), kissing numbers 6,218,175,600 and 75,411,000. In the paper's normalisation min = q-value, so in norms (x,x) the 5-modular trace lattice L_1 has minimum 16.
- Theorem 2.9: "For a ∈ N0 the trace lattice L_{1+aη⁻¹} is an (a² + 5a + 5)-modular lattice of minimum ≥ t + as."
- [SNIPPET] Catalogue page "Lattices obtained from the extremal unimodular 72 dimensional lattice": modular lattices "of level (n²+5n+5) and minimum 16+8n (n=0,1,2, ...)", and in the limit the density tends to that of Γ72.
- Resulting values of min·min* = (16+8a)²/(a²+5a+5), using the catalogue minima:

| a | level | min | det | min·min* |
|---|---|---|---|---|
| 0 | 5 | 16 | 5³⁶ | 51.2 |
| 1 | 11 | 24 | 11³⁶ | 52.4 |
| 2 | 19 | 32 | 19³⁶ | 53.9 |
| 3 | 29 | 40 | 29³⁶ | 55.2 |
| → ∞ | | | | → 64 from below |

- Corollary 2.8: "Let L be a golden lattice of dimension N. Then L_1 is an extremal 5-modular lattice if and only if N = 8 or N = 24." So the rank-72 5-modular lattice from Γ72 is far from extremal (16 versus 20).

### Extremal modular lattices in rank 72

Bound [READ, arXiv:1910.06587 Theorem 2.2, after Quebbemann]: min(L) ≤ 2 + 2⌊n·σ1(ℓ)/(24·σ0(ℓ))⌋, with jump dimensions J(ℓ) = 16, 12, 8, 8, 6, 4, 4, 4, 2 for ℓ = 2, 3, 5, 6, 7, 11, 14, 15, 23.

| level | extremal min in rank 72 | min·min* if extremal | smallest min giving ≥ 72 | status in rank 72 |
|---|---|---|---|---|
| 1 | 8 | 64 | — | exists (Γ72) |
| 2 | 10 | 50 | impossible | existence not found in sources |
| 3 | 14 | 65.3 | impossible | existence not found in sources |
| 5 | 20 | 80 | 20 (18 gives 64.8) | existence not found; not excluded by positivity [OWN-COMP] |
| 6 | 20 | 66.7 | impossible | existence not found in sources |
| 7 | 26 | 96.6 | 24 (22 gives 69.1) | extremal excluded [READ]; min 24 not excluded by positivity [OWN-COMP] |
| 11 | 38 | 131.3 | 30 (28 gives 71.3) | extremal excluded [READ] |
| 14 | 38 | 103.1 | 32 | extremal excluded [READ] |
| 15 | 38 | 96.3 | 34 | extremal excluded [READ] |
| 23 | 74 | 238 | 42 | extremal excluded [READ] |

The columns "min·min* if extremal" and "smallest min giving ≥ 72" are my own arithmetic.

Sources for the status column:

- [READ] Kubischta–Teixeira, "An elementary obstruction to extremal modular lattices", arXiv:2612.22402 (14 Dec 2026, not peer reviewed, and it states that ChatGPT was used to suggest ideas). Table 1 lists, for levels 7, 11, 14, 15, 23 "in all positive ranks", the ranks with known existence, earlier exclusions and unresolved cases. For level 7: known 2, 4, 6, 8, 10, 14, 16, 20; excluded 12, 18, 24; unresolved 22, 26, 28, 32, 34, 38, 40, 46, 52. "Every other admissible rank is excluded by negative coefficients or Blichfeldt's bound". So extremal lattices of levels 7, 11, 14, 15, 23 do not exist in rank 72.
- [READ] Nebe, arXiv:1910.06587, table of known extremal strongly modular lattices. It stops at dimension 48. In dimension 48: level 2 "≥6", levels 3, 5, 6 "?", level 7 and above "-". Nothing is said about rank 72 for levels 2, 3, 5, 6.
- [READ] Rains–Sloane, arXiv:math/0207294, §2: "For N = 3, lattices meeting the bound of Theorem 2 are known ... for n = 4–12, 16–24, 28, 32, and do not exist for n = 2, 14, 26 and 50." "Less is known for larger values of N, for which we refer the reader to the table in [48]." No rank-72 entry.
- **Not accessed:** Scharlau–Schulze-Pillot "Extremal lattices" (Springer 1999), Jürgens's thesis, and the Catalogue's table of modular lattices.

[OWN-COMP] Exact power-series check, 140 coefficients, script at `/tmp/claude-0/s/163932664219/scratchpad/agentE/work/ext.py` (validated against the known kissing numbers 42 for level 7 rank 6, 2400 for level 5 rank 16, 120 for level 5 rank 8, 6160 for level 7 rank 20):

- Level 5, weight 36: the extremal form 1 + 295,069,884,480 q¹⁰ + 1,150,556,400,000 q¹¹ + … has integral, nonnegative coefficients through q¹³⁹. So a 5-modular rank-72 lattice of minimum 20 (product 80) is not excluded by the scalar coefficient test. It would have kissing number 295,069,884,480.
- Level 7, weight 36: the extremal form (min 26) has negative coefficients at q¹⁴ and q¹⁶, in agreement with the exclusion above. The one-parameter family with minimum ≥ 24 has nonnegative coefficients exactly when the number of norm-24 vectors lies between about 4.464·10¹¹ and 5.218·10¹¹. So minimum 24 at level 7 (product 82.3) is not excluded by positivity either.
- Caveat: this assumes the theta series lies in the standard space spanned by θ^a·Δ^j. It tests positivity only, not Siegel or harmonic theta series constraints or the Kubischta–Teixeira L/2L obstruction.

### Bachoc–Nebe lattices

[READ, arXiv:1910.06587 §8] The M22-related construction gives "extremal lattices of minimum 8 in dimension 20, 40 and 80", so there is no Bachoc–Nebe lattice in rank 72. The same passage notes that the analogous sequence 18, 36, 72 fails at 18 ("the non-existence of an extremal 7-modular lattice in dimension 18 is known") and that the existence of an extremal 3-modular lattice in dimension 36 "is still open".

## 4. min(L)·min(L*) for group-invariant and strongly perfect lattices; upper bounds

- [READ] Hu–Nebe, arXiv:1905.07307, §5: "dual strongly perfect lattices realize a local maximum of the Bergé-Martinet invariant r(Λ) = min(Λ) min(Λ*) on the space of similarity classes of n-dimensional lattices." §2: the Hermite-constant bounds "also yield the best known upper bounds for the Bergé-Martinet invariant r(Λ) ... as r(Λ) ≤ γ_n²".
- [READ] Nebe, arXiv:1201.1834, Theorem 3.5 (Venkov): "Let L be a strongly perfect lattice of dimension n. Then min(L) min(L#) ≥ (n + 2)/3." For n = 72 this is only ≥ 24.7.
- [READ] Same survey, §4: all layers of an extremal even unimodular lattice of dimension 24a are spherical 11-designs. So Γ72 is strongly perfect and, being unimodular, dual strongly perfect; it is a local maximum of min·min* at value 64. Any lattice reaching 72 is therefore not a small deformation of Γ72.
- [READ] The Nebe–Venkov classification series (arXiv:math/0503446, 0809.0593, 1905.07307) reaches dimension 16 for dual strongly perfect lattices and the table of known strongly perfect lattices reaches dimension 26. No classification near dimension 72 was found.
- Upper bound for γ'_72: no dedicated published bound found.
  - [READ] Zubrilina, "Improved lattice-packing bounds in small dimensions", arXiv:2610.35830 (Oct 2026), Table 1, n = 72: best lattice density 1.45861·10⁻¹³, new upper bound 6.66598519·10⁻¹¹, Cohn–Elkies value 6.735796328·10⁻¹¹.
  - [OWN-COMP] Converting: γ_72 ≤ 8·(6.66598519·10⁻¹¹ / 1.45861·10⁻¹³)^{1/36} = 9.4837, hence min·min* ≤ γ_72² < 89.95 (89.99 from the Cohn–Elkies value). The target 72 is not excluded.
  - [READ] Mehra, "Extremal Geometry of Narain Lattices", arXiv:2612.03720 (Dec 2026, not peer reviewed), Table 2: "Values and bounds for the Bergé–Martinet constant through rank 48". Rank 48 entry: γ'_48 ∈ [6, 42.18749/(2π)), i.e. min·min* < 45.08, lower bound from P48n. Theorem 8.9 gives the chain γ'_n ≤ B_n ≤ R_n ≤ 4·b_n^{2/n}, where R_n is the bound from radial functions with f̂ = −f and b_n is the Cohn–Elkies bound. The paper has no rank-72 entry.
  - [READ, README only] GitHub zxcipo753/two-point-gaussian-berge-martinet-bound (Dec 2026): claims λ1(L)λ1(L*) < exp(−10⁻²⁰/4)·n/π² for n ≥ 10⁴⁵. Asymptotic only, not peer reviewed, irrelevant at n = 72.
- No paper was found that studies min(L)·min(L*) systematically for G-invariant lattices in ranks near 72. The closest is the golden-lattice family above.

## 5. Recent arXiv papers (2024–2026)

All [READ] at abstract or introduction level unless stated.

- Sakamoto, "Two Extremal Even Unimodular Lattices of Rank 88", arXiv:2609.15633 (Sept 2026): two extremal lattices (min 8) as Hermitian tensor products over Q(√−23) of a rank-4 lattice with trace lattice E8 and rank-11 lattices from ideals of Q(ζ23). Product min·min* = 64 in rank 88.
- Kubischta–Teixeira, arXiv:2612.22402 (Dec 2026): nonexistence of extremal strongly modular lattices at level 11 (ranks 14, 18, 22), level 14 (16, 20, 24, 28), level 15 (24, 28).
- Teixeira, arXiv:2609.27148 (Sept 2026): extremal strongly 6-modular lattices of ranks 20 and 28.
- Kubischta, arXiv:2611.07138 (Nov 2026): extremal odd unimodular lattices of rank 37 (min 4).
- Mehra, arXiv:2612.03720 (Dec 2026): Bergé–Martinet bounds through rank 48 (see section 4).
- Zubrilina, arXiv:2610.35830 (Oct 2026): improved lattice packing upper bounds, including n = 72.
- Oggier–Liu–Liu, arXiv:2501.08105 (Jan 2025): Rankin and Bergé–Martinet constants γ'_{n,l} from codes, small n only.
- Nebe, "The second minimum of Barnes-Wall lattices", arXiv:2603.23133 (2026): title seen in the arXiv listing only.
- Kamenetsky, arXiv:2611.01906, kissing numbers in dimensions 49–61; Dorofeev–Sun–Wang, arXiv:2607.20359, packings in dimensions 38–43: titles seen in the arXiv listing only.
- [READ, README only] GitHub HiroSakuraba/gamma72-leech96 (2026, informal): packings in dimensions 67–71 from sections of Γ72, and negative results for several rank-96 constructions. It says "Minimum norm 10 is not proved."
- arXiv full-text searches for "E-type" lattices and for Kitaoka tensor-product minima returned no 2024–2026 papers. No paper announcing a new non-E-type example or a rank-72 lattice with min·min* > 64 was found.

## What could not be accessed

- Nebe, "Some cyclo-quaternionic lattices" (J. Algebra 1998): full text. This leaves the class numbers, determinants and minima of the SL2(37) rank-72 lattices unanswered.
- Nebe–Parker (Math. Comp. 2014): full text; only the abstract via snippet.
- Scharlau–Schulze-Pillot, "Extremal lattices"; Jürgens's thesis; Skoruppa's "Rubens-project 72" preprint.
- The Nebe–Sloane Catalogue of Lattices (www.math.rwth-aachen.de is blocked), including the page ext72.html and the modular-lattice tables.
- export.arxiv.org (API) is blocked; arxiv.org search and PDFs worked.

Downloaded PDFs and text are in `/tmp/claude-0/s/163932664219/scratchpad/agentE/dl`.
