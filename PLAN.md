# Non-E-type lattices at small rank — plan, code, first results

Targets: an **extremal even unimodular lattice of rank 96** (min 10) and/or an
**extremal 3-modular lattice of rank 84** (min 16). Either one is an explicit
non-E-type lattice, because `min(L)·min(L#) > rank` (100 > 96, 256/3 > 84) and the
identity tensor `Σ e_i ⊗ e_i#` has norm = rank.

Everything here is Python (cypari2 + fpylll) or PARI/GP; nothing needs Magma.
Run `./setup.sh`, then `python3 scripts/validate.py` (≈ 1 min) before anything else.

**Status in one paragraph.** The uploaded material was read critically (§1). A
tested pipeline now builds Hermitian tensor products and ideal lattices and
tries to kill them (§2, §3). It reproduces Coulangeon–Nebe's `P48n = P ⊗ T`
over ℤ[(1+√−11)/2] as a positive control. A first systematic run of the rank-96
family `A ⊗ Leech` over ℚ(√−d), d = 19, 20, 23, 24 killed all but a handful of
candidates; ten left over at d = 19 are **undecided** (§4): they contain vectors
of norm 10 and no vector of norm ≤ 8 was found, but the tests run so far do not
cover tensors of rank 3 and 4, so they cannot yet separate minimum 8 from 10. Deciding them is step 1 of the plan (§5).

---

## 1. Critical review of the brief and the uploaded files

| # | Claim in the brief / skill | Verdict |
|---|---|---|
| 1 | Extremal theta data: rank 84 ℓ=3 kissing 119 421 161 244; rank 64 ℓ=5 kissing 21 281 280 000; level deaths ℓ=5 → 88, ℓ=7 → 30 | **Confirmed** independently (`etype/theta.py`, exact integers). Rank 96: kissing **565 866 362 880**. |
| 2 | Error log #4: "η(z)⁶η(3z)⁶ has Fricke eigenvalue −1, so it is not admissible; only +1 forms qualify" | **Misstated.** θ of an ℓ-modular lattice of rank 2k has eigenvalue (−i)^k, and a weight-k generator must have eigenvalue (−i)^k. Δ₃ = η(z)⁶η(3z)⁶ has −1 = (−i)⁶ and *is* a generator (θ_K12 = θ_A2⁶ − 36·… uses it). My module uses Δ₃ and reproduces the brief's numbers, so the numbers are right; the rule as written is not. |
| 3 | Dead end #1: "Hermitian tensor products give half the extremal minimum" | **Over-claimed.** Shown only over ℤ[ω]. In general split vectors of `A ⊗_{O_K} B` (A Hermitian unimodular, B in the target genus) have norm `hmin(A)·min(B)`, and `hmin(A)` grows like √d. Over ℚ(√−19) there is a rank-4 A with hmin 3, so split vectors of `A ⊗ Leech` have norm 12 > 10. The obstruction is the *non-split* vectors, exactly as in Γ72. |
| 4 | Dead end #2: "cyclotomic ideal lattices are capped by root discriminant, γ ≥ n/rd" | γ ≥ n/rd is a **lower** bound; "capped" is an empirical observation on 17 cyclotomic fields. Non-cyclotomic abelian CM fields (composita like ℚ(ζ28, √−19)) were not covered, and they are where today's candidates live. |
| 5 | First action: `Mass(L)` for rank 4 over ℚ(ζ17) decides the p = 17 route | **Decided: dead for enumeration.** Standard part 4·10¹⁷ (exact L-values; check: ∏L(0,χ_odd) = 256/34), local factor at 5 ≈ 5³², mass ≈ 10⁴⁰ (`scripts/mass_p17.py`; order of magnitude, factor at 17 ignored). |
| 6 | Skill P2′: Kneser-neighbour random walk in the rank-84 genus | **Hopeless, not merely large.** A random lattice of the genus has ≈ 10¹⁰ vectors of norm < 16 (Siegel mean); an unstructured walk never sees an extremal lattice. Only structured families make sense. Neighbour steps are still useful *inside* small Hermitian genera (bricks). |
| 7 | "Use BKZ / `ShortVectors` as the gate" | BKZ kills only when short vectors are plentiful. With the flat profile of these lattices, a norm-8 vector in a rank-96 unimodular lattice needs block size ≈ 90 to be found. **A BKZ "survivor" is not evidence of extremality.** |
| 8 | Uploaded `.magma` / `.m` files | None was ever run; all bricks are placeholders. Superseded by this repository. |
| 9 | "Rank 96 is a pure packing problem" (skill P4) | The tensor route applies there too; it is where the first undecided candidates are. |
| 10 | LP table (γ₄₄…γ₇₂) and "43 → 48" | Not re-verified: cohn.mit.edu is not reachable from this environment. See §6. |

Prior art read in full: Coulangeon–Nebe, arXiv:1201.1832. Relevant facts: Prop. 3.3
(`h(z,z) ≥ r·(d_r(L)d_r(M))^{1/r}` for a rank-r tensor, equality iff dual minimal
sections), §4 (`P48n = P₃ ⊗ T` over ℤ[(1+√−11)/2]; the Hermitian structures of
the Leech lattice over that ring are **not classified**), Thm 5.3 (Γ72: minimum 8
iff the Leech structure does not contain the Barnes lattice — 1 of 9 structures).
The paper does not treat rank 96 or 84.

---

## 2. The constructions (what the code can build)

**Convention.** K = ℚ(√−d), O_K = ℤ[η], η² − tη + N = 0. A lattice with O_K-structure
is a pair `(G, J)`: Gram matrix and the integer matrix of η. `G = Tr∘h`.

**(T) Hermitian tensor products** `A ⊗_{O_K} B` (`tensor_OK`). If A is Hermitian
unimodular (trace lattice of det d^m) and B has an O_K-structure, then `A ⊗ B`
lies in the genus of `B^m`. Necessary condition from split vectors:
`hmin(A)·min(B) ≥ target minimum`.

Rank 96 (B even unimodular with O_K-structure):

| rank_{O_K} A | B | need hmin(A) ≥ | first d where A exists (walks, `scripts/brick_survey.py`) |
|---|---|---|---|
| 2 | extremal rank 48 (min 6) | 2 | d = 11, 15, 19, 20, … |
| 3 | rank 32, min 4 | 3 | d = 20, 23, 31 |
| 4 | Leech | 3 | d = 19, 20, 23, 24, 31 (not 3, 7, 8, 11, 15) |
| 12 | E8 | 5 | open (ℤ-rank 24, min 10, det d¹²) |

Rank 84 (B 3-modular via an element c ∈ O_K with c·c̄ = 3, so K ∈ {ℚ(√−2), ℚ(√−3), ℚ(√−11)}):
the only arithmetically possible brick pair is rank-2 A with hmin 2 (exists for
d = 8, 11) and **B = an extremal 3-modular lattice of rank 42 (min 8) with
O_K-structure**, itself not known to exist. So for rank 84 the tensor route
reduces to a rank-42 search; ideal lattices over degree-84 fields are the
direct alternative.

**(I) Ideal lattices** over a CM field L (`gp/ideal_lattices.gp`): pairs (I, α) with
`α·I·Ī·Diff_L = (c)`; c = 1 unimodular, c = √−d Hermitian unimodular over O_K,
c with c·c̄ = ℓ gives ℓ-modular. Full enumeration over the class group works up
to degree ≈ 32. For degree 84/96, `twist(nf, s, I, Q)` replaces I by `I·Q/Q̄`,
which preserves the equation for *every* ideal Q: the family can be sampled
with `nfinit` only, no class group.

**(N) Kneser neighbours** of Hermitian lattices at split primes (`neighbour`),
used to enumerate brick genera.

**Kill tests.** `bkz_shortest` (exact norm of the vector found; upper bound on
the minimum) and `rank2_kill` (all tensors `a₁⊗p₁ + a₂⊗p₂` on sections spanned
by short vectors; exact minima of the 8-dimensional sublattices).

---

## 3. Validation (all passing)

- Theta ring: E8 240, Leech 196 560, P48 52 416 000, Γ72 6 218 175 600, D4 24,
  BW16 4320, K12 756 and its full θ to q¹⁰, Barnes 42, ℓ=5 rank 8: 120.
- Tensor: `O⊗O`, `T⊗T` (min 4 = the identity tensor, as predicted).
- Ideal lattices over ℚ(ζ13, √−11): class group C35, even unimodular rank 24;
  root-free ones are Leech with a ℤ[η]-structure.
- **Control (C–N Cor. 4.2):** `P ⊗ T`, rank 48: for some structures P the kill
  test finds norm 4 at once, for the others nothing below 6 (the extremal P48n).

---

## 4. First results

### 4.1 Rank 96: `A ⊗_{O_K} Leech`, A of rank 4, hmin 3

Leech structures: ideal lattices over ℚ(ζ_m, √−d), φ(m) = 12 (m = 13, 21, 28, 36).
Counts are ideal-lattice classes, not isometry classes (many coincide).

| d | rank-4 bricks with hmin ≥ 3 (ℤ-min, kissing) | Leech structures used | candidates | killed by LLL/BKZ-50 (norm found) | not killed |
|---|---|---|---|---|---|
| 19 | (6,20), (6,24) | 420 | 840 | 827 (norm 4, 6 or 8) | **13**, all with brick (6,20) |
| 20 | (6,16) | 359 | 359 | 359 | 0 |
| 24 | (6,16) | 348 | 348 | 348 | 0 |
| 23 | (6,8), (6,12), (6,14), (6,16), (6,24), (8,66) | 926 | 5556 | 5556 (norm 4, 6 or 8) | 0 |

Follow-up on the 13 (d = 19):
- `scripts/rank2_test.py` (tensors `a₁⊗p₁ + a₂⊗p₂` on sections spanned by minimal
  vectors, exact 8-dimensional minima) **kills 3 more** with explicit norm-8
  vectors (Leech #93, #136, #318) — vectors BKZ-50 had missed, which is the
  practical proof of row 7 of §1.
- The remaining **10** (Leech #30, 81, 82, 109, 149, 160, 259, 260, 366 from
  m = 28 and #364 from m = 13) show the same 66 section types and are probably
  one or two isometry classes. For #81, `scripts/section_test.py` searched all
  50 sublattices `A₂ ⊗ P` (dimension 48) for sections A₂ spanned by vectors of
  norm ≤ 8: smallest norm found is **10**, attained on the four sections of
  determinant 4. BKZ up to block 70 on the full lattice also returns 10.
- The ten have the same Hermitian automorphism group order, **|Aut_{O_K}(P)| = 4368 =
  2·|SL₂(13)|** (PARI `qfauto` with the forms G and G(2J−1)), the order of
  Coulangeon–Nebe's P₃ (Aut SL₂(13).2), the structure that gives P48n over ℚ(√−11).
  They are very probably one lattice. #0 (killed) has |Aut| = 52.

#### 4.1.1 Exact decision procedure (running for #81)

For z ∈ A ⊗ P of rank r there is a primitive rank-r section A_r of A with
z = Σ bᵢ ⊗ xᵢ, (bᵢ) a basis of A_r, and h(z,z) = tr(W_r · X̄), where W_r = Gram(A_r)
and X = Gram(x₁,…,x_r) (positive definite, entries in 𝔇⁻¹, integer diagonal ≥ 2,
no vector of norm 1 in (O_K^r, X)).
- r = 1: h ≥ 3·2 = 6 > 4. Excluded.
- r ≥ 2: Coulangeon's Prop. 3.2 plus Hermite bounds for d_r(P) (Z-sections of
  Leech have minimum 4; γ₄ = √2, γ₆ = (64/3)^{1/6}) give det A₂ ≤ 9.50 and
  det A₃ ≤ 14.18. Enumerated completely: **19** classes of rank-2 sections
  (via a minimal vector w₁ and a second vector bounded with the covering radius
  1.316 of O_K) and **233** classes of rank-3 sections (w^⊥ for h(w,w) ≤ 14).
- For W = W_r, `etype/certify.py: enumerate_X` lists every X with tr(W X̄) ≤ 4
  (Fincke–Pohst in the Cholesky coordinates of W⁻¹; finite and exact).
  Result: 23 (r = 2), 88 (r = 3), 239 337 (r = 4) shapes.
- Necessary filter: the Hermitian products between minimal vectors of
  (O_K^r, X) must occur between minimal vectors of P. The complete table
  for P (all 196 560² pairs) has 67 values; the filter removes 94 182 shapes.
- O_K-isometry classes (`qfisom` on the pair (G, G(2J−1))): **7926** (2 / 15 / 7909).
- For each class: exhaustive search for an O_K-linear isometric embedding into P.
  The frame is chosen from minimal vectors so that the prescribed products are
  rare in P; the first frame vector runs over the **45 orbits of Aut(P)** on the
  minimal vectors; the final map is checked to be integral.

**z of norm ≤ 8 exists ⟺ some class embeds.** All classes embed nowhere ⟹ min(A ⊗ P) = 10,
i.e. an extremal even unimodular lattice of rank 96. Classes whose minimal
vectors do not span are reported separately and need norm-6 frame vectors.

Control (`scripts/control_rank48.py`, Coulangeon–Nebe Prop. 4.1): for P ⊗ T over
ℚ(√−11) the same pipeline enumerates exactly the three shapes T, L_K, L̄_K, finds an
embedding for structures with min 4, and finds none for the SL₂(13).2 structure
(P48n). **Passed** for the negative case (P48n: no shape embeds). Positive case on d = 19
itself (`scripts/control_d19.py`, production brick and shapes): for killed candidates
whose BKZ norm-8 vector has tensor rank 4, the vector's X occurs *exactly* in the
production list and the search finds its embedding (**passed**, Leech #56, #71).
Also checked numerically: h(z,z) = tr(W̄·X) with the conjugation used in the code
(an earlier version of the d = 19 control failed only because it used a rank-2 vector).

**Result: DECIDED, minimum 8.** The embedding search found 14 shape classes (all rank 4)
that embed into P. Each gives an explicit z ∈ A ⊗ P (`scripts/verify_kill.py`):
integral coordinates in the lattice basis, norm **exactly 8** in the 96-dimensional
Gram matrix (three verified and stored in `results/decide_d19_81/kill_vectors.pkl`).
The other nine undecided structures (#30, 82, 109, 149, 160, 259, 260, 364, 366) are
O_K-isometric to #81 (`qfisom`), so they give the same lattice.

**Conclusion: every A ⊗ Leech candidate over ℚ(√−19), ℚ(√−20), ℚ(√−23), ℚ(√−24)
has minimum ≤ 8.** None is extremal. Lessons:
- BKZ up to block 70 did not find these norm-8 vectors; the exact shape+embedding
  method did. For every future candidate, the exact method is the gate.
- The method is general: it decides min(A ⊗_{O_K} P) for any brick A of small rank
  and any P with a large automorphism group, at a cost of hours.

### 4.2 Bricks (rank 4, Hermitian unimodular) — complete genera, checked against Schiemann

`scripts/bricks.py` walks from O_K⁴ *and* from rank-4 ideal lattices over ℚ(ζ_k)·K
(these reach the even genera), with classes up to O_K-isometry (`qfisom`). Class numbers
agree exactly with Schiemann, J. Symb. Comp. 26 (1998), Tables 1–2:

| K | genus | classes found | Schiemann | best Hermitian min (classes) |
|---|---|---|---|---|
| ℚ(√−5), d = 20 | odd / even | 18 / 13 | 18 / 13 | 3 / **4** (3 classes, kissing 120) |
| ℚ(√−6), d = 24 | odd / even | 28 / 16 | 28 / 9 + 7 (two spaces) | 3 / **4** (4 classes) |
| ℚ(√−31) | I | 216 | 216 | 4 (3 classes) |
| ℚ(√−43) | I | 69 | 69 | **5** (1 class) |
| ℚ(√−67) | I | 301 | 301 | **6** (2 classes); 5 (30 classes) |
| ℚ(√−11) | I | — | 6 | 2 → `A ⊗ Leech` over ℚ(√−11) impossible |

### 4.3 Rank 96 with the new bricks (BKZ-50 pre-filter, then exact test)

BKZ-50 kills (rigorous: explicit vectors) and survivors, `A ⊗ Leech`:

| K | bricks used (hmin) | Leech structures | candidates | killed by BKZ | BKZ survivors |
|---|---|---|---|---|---|
| ℚ(√−5) | 3 even bricks (4) | 359 | 1077 | 1035 | 42, all killed exactly (below) |
| ℚ(√−6) | 4 even bricks (4) | 348 | 1392 | 1378 | 14 (all brick #6, not free), all killed exactly (below) |
| ℚ(√−43) | 1 brick (5) | 357 (m = 28, 21) | 357 | 357 (mostly norm 6) | 0 |
| ℚ(√−43) | 11 bricks (4) | 357 | 3927 | all dead: explicit norm-8 vectors (see below) | 0 |
| ℚ(√−67) | 2 bricks (6) | — | — | Leech structures not yet computed (PARI stack) | — |

Family-level kill over ℚ(√−43), hmin-4 bricks (certificates supplied externally,
checked independently by `scripts/verify_d43_family.py`): bricks 3, 4, 5, 17, 19, 20,
26, 27 each contain a, b with h(a,a) = 4, h(b,b) = 12, h(a,b) = 2ω; every one of the
357 Leech structures contains norm-4 y, z with z ≡ Jy (mod 2). Then t = a⊗x + b⊗y,
x = (z − Jy)/2, lies in the tensor product and has norm exactly 8 in all
8 × 357 = 2856 pairs (0 failures).

The remaining hmin-4 bricks 6, 7, 18 (`scripts/brick_sections_kill.py`): each has a saturated
rank-2 O_K-section X of Hermitian det 4 (from brick vectors with h ≤ 10, h(a) ≥ 6), and for
every one of the 357 Leech structures the rank-48 lattice X ⊗ P ⊂ A ⊗ P contains a vector
of norm 8 (BKZ-30 in rank 48, about a second per pair). For bricks 6 and 7, BKZ-40/50 on the
full rank-96 lattice misses about half of these, even with six re-randomised attempts. In the
brick 7 ⊗ Leech 0 case the Leech side of the kill is a section of minimum 6, which pairs of
norm-4 vectors cannot produce. All 3 × 357 = 1071 vectors were rechecked by
`scripts/verify_secX_d43.py`: integral in the basis HNF(Pm)/D of A ⊗_{O_K} P (det 1, even)
and norm 8 by integer arithmetic (0 failures). Vectors: `results/secX_d43_{6,7,18}.jsonl`.

**So every A ⊗ Leech over ℚ(√−43) with hmin(A) ≥ 4 has minimum ≤ 8** (11 bricks × 357
Leech structures; the hmin-5 brick was already dead by BKZ). Caveat: the 357 O_K-structures
come from ideal lattices with m = 28, 21, and it is not proved that this list is complete.

A larger brick minimum does **not** help: the hmin-5 brick over ℚ(√−43) gives
vectors of norm 6, shorter than the hmin-3/4 bricks.

Exact follow-up (BKZ survivors are not evidence; §4.1.1):
- ℚ(√−5), brick #4 ⊗ Leech #111 (|Aut_h(P)| = 84): **killed**, explicit vector of
  norm 8 (`scripts/kill_stream.py`, 3397 shape classes searched).
- The killing shape transferred: Leech #145 **killed** (explicit norm-8 vector);
  for the other brick-4 survivors tested so far the shape does not occur — those
  stay undecided until their own kill test or full decision.
- Brick #3 survivors (|Aut_h(P)| = 2184 = |SL₂(13)|, the same symmetry as the dead
  d = 19 lattice): see the next item.
- **All 42 ℚ(√−5) survivors killed** (23 Dec 2026). Raw Leech indices are recovered from the
  shuffled survivor names by `scripts/d20_survivors.py`, which checks each against the stored Gram.
  Bricks 4 (24 survivors) and 5 (16) each have a saturated rank-2 section X of det 3, and
  X ⊗ P (rank 48) contains a norm-8 vector in every case (`D=20 scripts/brick_sections_kill.py`).
  Brick 3 (2 survivors) has no section of det < 4, and sections of det ≤ 10 fail. BKZ-70
  on the full lattice kills Leech 41, with a vector of tensor rank 4 (the brick side has
  index 16 in the brick). Leech 16 is O_K-isometric to Leech 41 (`scripts/d20_isom.py`),
  so 1 ⊗ U⁻¹ carries that vector over (`scripts/d20_transfer.py`); BKZ-70 alone stops at 10
  there. All 42 vectors were rechecked by `D=20 scripts/verify_secX.py 3 4 5`: integral in
  A ⊗_{O_K} P, norm 8, 0 failures. Vectors: `results/secX_d20_{3,4,5}.jsonl`.
- **All 14 ℚ(√−6) survivors killed** (23 Dec 2026; all brick 6, raw Leech indices
  0, 7, 10, 13, 25, 27, 61, 79, 136, 196, 217, 223, 232, 254 via `D=24 scripts/survivors.py`).
  Brick 6 has a saturated rank-2 section X of det 3. X ⊗ P (rank 48) gives norm **6** for
  Leech 0, 7, 25, 136 and norm 8 for the other ten; BKZ-60 on the full rank-96 lattice had
  missed even the norm-6 vectors. Rechecked by `D=24 scripts/verify_secX.py 6`: 14 records,
  norms {6: 4, 8: 10}, 0 failures. Vectors: `results/secX_d24_6.jsonl`.
- BKZ with rerandomised bases is *weaker* than plain BKZ here (d = 19 control:
  best 12 over 12 tries vs. 10), so no cheap heuristic screen is available.

### 4.4 p = 17 route for (ℓ = 5, rank 64)

Mass ≈ 10⁴⁰: genus enumeration is out. A prescribed *group* or a tensor/ideal
construction is the only way in; the pipeline applies unchanged (5 = c·c̄ in
ℚ(√−1), ℚ(√−11), ℚ(√−19), ℚ(√−5)).

---

## 5. Plan

**Step 1 — decide the undecided rank-96 candidates.** **Done** (§4.1.1): minimum 8.
Stored in `results/SURVIVOR_rank96_d19_*.json` (regenerate with
`scripts/rank96_tensor.py 5 1`). In order of cost:
1. Identify the isometry classes among the 10, then extend `rank2_kill` /
   `section_test.py` to rank 3 (72-dimensional sublattices `A₃ ⊗ P`) and rank 4,
   and to sections spanned by longer vectors. By C–N Prop. 3.3
   a vector of norm 8 of rank r needs sections with `d_r(A)·d_r(P) ≤ (4/r)^r`;
   r = 1 is excluded, r = 2, 3, 4 are finite enumerations.
2. A full sieve (G6K) in dimension 96 on a larger machine. Heuristic, but it
   returns essentially all vectors up to √(4/3)·λ₁, so a norm-8 vector would show.
3. If still alive: proof of minimum 10 along C–N §5 (bounds on `d_r` of the
   Leech structure + representation numbers).
Expectation, stated plainly: an extremal rank-96 lattice would be a major
result, and the prior is strongly that these candidates have minimum 8.

**Step 2 — widen the rank-96 tensor family.** (Now the main line; hours each.)
- Bricks of Hermitian minimum 4 from Schiemann's *even* genera (ℚ(√−5), ℚ(√−6), rank 4)
  and from ℚ(√−23) / ℚ(√−31) (rank 4, min 4): split vectors of norm 16, so only the
  non-split ones matter. Generate them by neighbour walks from an even start lattice.
- Leech structures with a large Hermitian automorphism group: by Nebe (JNT 161, 2016,
  Thm 3.8), an extremal 96-dimensional lattice with an automorphism of prime order
  p > 7 has p ∈ {13, 17} acting fixed-point-freely, or types 11−(8,16)−8 / 13−(7,12)−7.
  Structures with SL₂(13)-type symmetry (as here) or order-17 symmetry are the natural
  ones; the dead candidate had exactly the order-13 symmetry.
- More fields: `scripts/rank96_tensor.py N t` for d = 31, 35, 39, 40, 43, 47.
- More Leech structures: m with φ(m) = 12 covers only structures with a cyclic
  symmetry; add neighbour walks in the rank-12 Hermitian genus.
- Rank-2 bricks × extremal rank-48 lattices with O_K-structure (ideal lattices
  over ℚ(ζ_m, √−d), φ(m) = 24: degree 48, `bnfinit` is slow — use `twist`).
- Rank-3 bricks × rank-32 lattices of minimum 4 (d = 20, 23, 31).

**Step 3 — rank 84.**
- Search extremal 3-modular lattices of rank 42 with ℤ[(1+√−11)/2]- or
  ℤ[√−2]-structure (ideal lattices over ℚ(√−11)·ℚ(ζ43)⁺ and ·ℚ(ζ49)⁺, degree 42),
  then tensor with the rank-2 brick.
- Ideal lattices over degree-84 CM fields containing c with c·c̄ = 3
  (ℚ(ζ129), ℚ(ζ147), ℚ(ζ43, √−11), ℚ(ζ49, √−11), ℚ(ζ43, √−2), …) via `twist`.

**Step 4 — rank 64, ℓ = 5** with the same code (bricks × 5-modular lattices of
rank 16/32 with O_K-structure).

**Step 5 — E-type bound.** See §6.

---

## 6. Extending Kitaoka's bound (43 → ?)

Kitaoka's argument gives E-type for rank ≤ R as soon as γ_r < √r for 2 ≤ r ≤ R.
With the linear-programming bounds this is claimed for R = 48, and the trend in
the brief's table crosses zero near r ≈ 51.4. To turn this into a statement:
1. obtain the certified LP bounds for r = 44…51 (Cohn's table; not reachable
   from here) or recompute them with rigorous arithmetic;
2. r = 49, 50, 51 have margins of roughly 1.4 %, 0.8 %, 0.2 % in γ — the last
   needs a near-optimal, rigorously verified LP certificate;
3. beyond 51 the LP bound itself exceeds √r, so new input is needed (the
   "defect estimate" of the skill notes, or any bound on γ′ₙ below γₙ).
This track is independent of the constructions and not started in code.

---

## 7. Literature that would help (please send if available)

- Cohn's sphere-packing bound table (cohn.mit.edu/sphere-packing) — for §6.
- Hentschel–Krieg–Nebe, *On the classification of even unimodular lattices with
  a complex structure* (Int. J. Number Theory 2012) — Leech structures, masses.
- Nebe, *On automorphisms of extremal even unimodular lattices* (arXiv:1008.2862
  and 1212.0865) and anything on dimension 96 — to prune automorphism types.
- Coulangeon, *Tensor products of Hermitian lattices*, Acta Arith. 92 (2000).
- Schiemann, *Classification of Hermitian forms with the neighbour method* —
  to certify completeness of the brick lists.

---

## 8. Files

| path | purpose |
|---|---|
| `setup.sh` | dependencies + fplll BKZ strategies |
| `gp/ideal_lattices.gp` | ideal lattices over CM fields, twisting, Kronecker product (pure GP) |
| `etype/core.py` | Gram tools, Hermitian ↔ ℤ, `tensor_OK`, `neighbour`, `bkz_shortest` |
| `etype/search.py` | `ideal_family`, `leech_structures`, `brick_walk`, `rank2_kill` |
| `etype/theta.py` | exact extremal theta series, ℓ ∈ {1, 2, 3, 5, 7} |
| `scripts/validate.py` | validation harness (run first) |
| `scripts/brick_survey.py` | Hermitian minima of small unimodular genera |
| `scripts/rank96_tensor.py` | the rank-96 `A ⊗ Leech` search for one field |
| `scripts/attack.py`, `scripts/rank2_test.py`, `scripts/section_test.py` | heuristic kill tests (superseded by the exact method) |
| `etype/certify.py` | exact enumeration of Gram shapes X with tr(W̄X) ≤ T |
| `etype/represent.py` | Hermitian automorphisms/isometries (qfauto/qfisom), exhaustive embedding search |
| `scripts/shapes.py`, `scripts/decide.py` | exact decision of min(A ⊗ P) ≤ 8: sections → shapes → classes → embeddings |
| `scripts/verify_kill.py` | turns an embedding into an explicit short vector and checks its norm exactly |
| `scripts/control_rank48.py`, `scripts/control_d19.py` | negative / positive controls of the exact method |
| `scripts/leech_types.py`, `scripts/leech_with_zeta.py` | inner-product table of minimal vectors; ζ_m-action of ideal-lattice structures |
| `scripts/mass_p17.py` | mass estimate for the p = 17 genus |
| `results/`, `logs/` | outputs of the runs reported in §4 |
| `archive/` | the uploaded brief and files, unchanged |

---

## 8. Campaign after the A ⊗ Leech family (23 Dec 2026)

### 8.1 What the kills taught us

1. **A ⊗ Leech with a rank-4 brick is structurally weak, not unlucky.** Every kill so far is
   a small-section effect. By C–N Prop. 3.3 a tensor of rank r has
   `h ≥ r·(d_r(A)·d_r(B))^{1/r}`, and the kills sit where that product is small: brick
   sections of det 3 or 4 against Leech sections of det < 1 (d = 43: brick det 4, Leech
   det 32/43 to 39/43). Raising d raises hmin(A) and d_2(A) but lowers d_2(Leech) at the
   same rate (a J-stable rank-4 section has ℤ-det (d·d_2)², bounded below only by 64), so
   the product does not improve with d. The hmin-5 brick giving norm 6 is the same effect.
2. **The side with small O_K-rank bounds the tensor rank.** Tensor rank ≤ min(rank A, rank B).
   Families where one factor has O_K-rank 2 need only rank-2 control: one invariant.
3. **Cheap exact kills exist and BKZ-96 is unreliable in both directions.** X ⊗ B for a
   small-det section X of the brick (rank 48, 1 s) found vectors that BKZ-50/60/70 on rank 96
   missed (including norm 6); conversely one kill needed BKZ-70 and had tensor rank 4.
4. **Structure lists contain duplicates** (ℚ(√−5): Leech 16 ≅ Leech 41 over O_K). Deduplicate
   before any search; transfer kills along isometries.

### 8.2 Screening protocol for every family (in this order)

| step | test | cost | outcome |
|---|---|---|---|
| S0 | deduplicate both factors up to O_K-isometry and conjugation (`qfisom` on [G, G(2J−t)]) | s | fewer pairs |
| S1 | section score: min over r of `r·(d_r(A)·d_r(B))^{1/r}` from enumerated small sections | s | rank candidates; score ≥ target/2 for all r is a *proof* |
| S2 | section kill X ⊗ B (and A ⊗ Y for small sections Y of B), rank ≤ 48, BKZ-30 | 1 s | explicit vector |
| S3 | BKZ-70 on the full lattice, then isometry transfer | 10 min | explicit vector |
| S4 | exact decision (`etype/exact.py`, shapes + embedding search) | hours | vector or proof |
| S5 | G6K sieve on a larger machine; proof along C–N §5 | days | only for a survivor of S4 |

Positive controls that must pass before any survivor is believed (S2–S4 must *not* kill
them, and must kill their known bad siblings): Γ72 = Barnes ⊗ Leech over ℤ[(1+√−7)/2]
(1 good structure of 9), P48n = P ⊗ T over ℤ[(1+√−11)/2] (done for BKZ; redo for S2/S4),
and the rank-88 lattice of arXiv:2609.15633 (E8-structure ⊗ rank-11 J), not yet reproduced.

### 8.3 Campaigns, ranked by (chance × cheapness)

**C1 — rank 64, ℓ = 5, min 18: `N16 ⊗ A4` (smallest live rank; reuses our bricks).**
B = extremal 5-modular lattice of rank 16 (min 6) with O_K-structure (O_K-rank 8), A = our
rank-4 bricks with hmin ≥ 3 (d = 19, 20, 23, 24, 31; hmin 4 for d = 20, 24, 43). Split norm
6·3 = 18 = target, so hmin-3 bricks are admissible and hmin-4 bricks have margin. Tensor rank
≤ 4; all tools exist. Work: (i) list 5-modular rank-16 min-6 lattices with O_K-structure as
ideal lattices over ℚ(ζ_m, √−d), φ(m) = 8 (m = 15, 16, 20, 24, 30), c·c̄ = 5 or via the
`twist`; (ii) S0–S4. Variants in the same code: rank-8 5-modular (min 4) ⊗ rank-8 J with
hmin 5; rank-32 5-modular min 10 (existence open) ⊗ rank-2 brick with hmin 2.
Kill: any vector of norm ≤ 16. Acceptance: det 5³², even, kissing 21 281 280 000.

**C2 — rank 96: `E8 ⊗ J12` (the pattern that produced rank 88).**
E8 with O_K-structure (O_K-rank 4) ⊗ J Hermitian unimodular of O_K-rank 12 with hmin ≥ 5
(ℤ-rank 24, det d¹², min 10). Tensor rank ≤ 4, and the hard invariants live on J, a
24-dimensional lattice: sufficient for min 10 is `d_2(E)·d_2(J) ≥ 6.25`, `d_3(J) ≥ 4.63`
(d_3(E) = d_1(E) = 1), `d_4(J) ≥ 2.44`, all computable exactly. Sources of J: ideal lattices
over degree-24 CM fields containing K (ℚ(ζ_m), φ(m) = 24: m = 35, 39, 45, 52, 56, 72, 84;
composita ℚ(ζ_m, √−d) with φ(m) = 12), then neighbour walks in the genus from the best
ones, steered by the section score. Fields: d with a dense enough rank-24 lattice of det d¹²
and min 10, i.e. d ≥ 23; start with d = 23 (as at rank 88), 31, 39, 47.
First step is the control: reproduce the rank-88 lattice and its proof with our code.

**C3 — rank 96: `A2 ⊗ P48` (only tensor rank 2 to control).**
A = rank-2 Hermitian unimodular brick with hmin 2 (d = 11, 15, 19, 20, …; split norm 12),
B = extremal even unimodular rank 48 with O_K-structure. min ≥ 10 iff no rank-2 O_K-section
W of B has min(A ⊗ W) ≤ 4, a condition on pairs of short vectors of B with large |h(x, y)|,
the exact analogue of C–N Thm 5.3 for Γ72. Work: (i) O_K-structures on P48n/p/q/m: from their
constructions (d = 11 for P48n) and as ideal lattices over degree-48 CM fields containing
ℚ(√−d) (ℚ(ζ_m), φ(m) = 48: m = 65, 104, 105, 112, 140, 144, 156, 168, 180, via `twist`);
(ii) per structure, orbit representatives of minimal vectors under Aut_h(B) and the pair
invariant; (iii) S2 with Y = small sections of B (A ⊗ Y has rank 8: instant).
Cost is dominated by (i); the decision itself is finite and small.

**C4 — rank 84, ℓ = 3, min 16: `K12 ⊗ J7` and relatives.**
K12 with O_K-structure (O_K-rank 6, Hermitian min 2) ⊗ J Hermitian unimodular of rank 7 with
hmin ≥ 4 (ℤ-rank 14, det d⁷, min 8: needs d ≥ 15 or so; d = 11 would need a record
14-dimensional lattice). The product lies in the genus of K12⁷. Tensor rank ≤ 6. Relatives:
rank-14 extremal 3-modular (min 4) ⊗ J6; rank-24/26/28 3-modular (min 6) ⊗ rank-3 brick
with hmin 3. Needs: which d admit an O_K-structure on K12 (an endomorphism J with
J·J* = N; to be computed in Aut/End of K12, not assumed).

**C5 — close A ⊗ Leech cheaply.** With S0 + S2 the remaining fields (d = 23 hmin-4 bricks,
31, 35, 39, 40, 47, 67) cost seconds per pair. Expected outcome: all dead; value: a clean
negative statement with explicit vectors, plus the d_2 data supporting 8.1(1). Same for
rank-3 bricks ⊗ rank-32 lattices of min 4 (d = 20, 23, 31).

**C6 — independent of constructions:** the 43 → 48 E-type note (§6) and the explicit
class-field-tower witness (rank ≈ 7040). Writing tasks; no search.

### 8.4 Order of work and stop rules

1. Infrastructure (1–2 days): S0 and S1 as library functions; `brick_sections_kill.py`
   generalised to either factor and to rank-3 sections; the three positive controls.
2. C1 (days): smallest rank, existing bricks. Stop rule: all pairs dead at S2/S3 for
   d ≤ 43 and both variants ⇒ record the section data and move on.
3. C2 and C3 in parallel (C3's structure search is mostly waiting on `nfinit`).
4. C5 in the background whenever cores are idle. C4 after C1, reusing its code.
5. Any S3 survivor: S4 immediately, then tell the user before S5.

Stated plainly: every target here is a new density record in its dimension, so the prior for
each single candidate is low. The campaign is ordered so that failures are cheap, explicit and
informative, and so that a survivor is believable because the controls passed.

### 8.5 Status after the first pass (23 Dec 2026)

**Controls.**
- Rank 88 (arXiv:2609.15633), `scripts/control_rank88.py`: E rebuilt from the printed Hermitian Gram over
  ℤ[(1+√−23)/2] (even unimodular, 240 roots), J = all three ideal classes of ℚ(ζ23) from our own code
  (ℤ-min 12, kissing 506 / 1012 / 1012). E ⊗ J is even unimodular of rank 88 and BKZ-60 finds norm 8 and
  nothing shorter in all three; split vectors have norm 12. Passed.
- Γ72, `scripts/control_rank72.py`: Barnes (det 7³, min 4, kissing 42) ⊗ the 14 Leech structures from
  ℚ(ζ13, √−7): shortest found 8 in all 14. Passed on the positive side only: this family contains no bad
  sibling (the qfisom deduplication of Leech structures was too slow and is skipped here).
  **Corrected in §8.23:** at least two of these structures have minimum 6; BKZ on the single LLL basis missed
  the norm-6 vectors.
- P48n: BKZ control as before (§3). Not redone with the section tools.
- A bug found on the way: `bkz_shortest(target=…)` stops at the target, so a screen with kill target T
  reports T for anything ≤ T. All screens now run with no early stop when the *value* matters.

**C1, rank 64, 5-modular genus, target min 18.** Building blocks are ideal lattices over ℚ(ζ_m, √−d)
(`modular_family`, `norm_ideals` in `gp/ideal_lattices.gp`); every product is checked (rank 64, det 5³²,
even, level 5) and attacked by BKZ-60; every vector is recomputed with Python integers.

| variant | blocks found | best minimum reached (target 18) |
|---|---|---|
| (a) N16 (min 6) ⊗ rank-4 brick, hmin 3 | no rank-16 block of min 6 for any d: all have min ≤ 4 (kissing 240 for the best). Guided neighbour walks in the Hermitian genus stall at 48 (d = 19) and 16 (d = 23) vectors of norm 4 | not reached |
| (c) B8 (5-modular, min 4, kissing 120) ⊗ J8 (unimodular, ℤ-min ≥ 10) | d = 23: 1 pair, d = 35: 14 pairs | ≤ 12 (LLL alone) |
| (d) E8-structure ⊗ J (ℤ-det (5d)⁸, ℤ-min ≥ 18), the rank-88 pattern | d = 15: 35 pairs, 19: 10, 23: 18, 31: 228, 35: 140, 39: 20, 43: 184, 47: 540; none for d = 8, 11, 20, 24, 40 | **14** at best (4 pairs at d = 47, BKZ-60 upper bound); 12 for d = 15, 23, 31, 35, 43; 8 for d = 19, 39 |

No survivor, and no near miss: the best lattices have vectors of norm 12, two thirds of the target. A first
reading of 16 for 19 pairs was the early-stop artefact above; with it removed they give 8–12.
Not covered yet: J over composita with totally real octic fields (class group too slow; needs `twist`
sampling), rank-16 blocks of min 6 from non-ideal constructions, variant (b) (d = 43, 67).

### 8.6 The order-17 gate (23 Dec 2026): closed

`gp/mass_hermitian.gp` (run: `python3 -c "import cypari2; cypari2.Pari()('read(\"gp/mass_hermitian.gp\")')"`)
computes the mass of the genus of rank-4 Hermitian ℤ[ζ17]-lattices whose trace lattice has rank 64 and
det 5³². Local data: 5 is inert in ℚ(ζ17) (order of 5 mod 17 is 16), so the Jordan type at 5 is
(unimodular rank 2) ⊥ (5-modular rank 2), q = 5⁸; at 17 the lattice is of the same type as a unimodular
trace lattice (λ = 1). Formula: Mass = 2^{1−nd} ∏_{j≤n} |L_F(1−j, χ^j)| ∏ λ_v, with exact L-values from
generalised Bernoulli numbers and λ₅ = (q²−q+1)(q²+1).

Validation (exact): E8 over ℤ[ω] gives 1/155520 = 1/|G₃₂|; D4⊥D4 over ℤ[ω] (same Jordan type at the inert
prime 2) gives 1/10368 = 1/(2·72²); E8 over ℤ[ζ5] gives 1/600; rank 1 over ℚ(ζ_m), m = 12, 15, 20, 24, 60
gives 1/m.

| genus | mass |
|---|---|
| rank 4 over ℤ[ζ17], unimodular trace lattice (rank 64) | 4.1·10¹⁷ |
| rank 4 over ℤ[ζ17], trace lattice of det 5³² | **9.6·10³⁹** (≥ 3.3·10⁴¹ classes) |

The genus cannot be enumerated: an automorphism of order 17 alone is far too small a group. Base masses
(all λ_v = 1, so only orders of magnitude) for other cyclotomic structures of trace rank 64:
rank 4: ζ32 4·10²¹, ζ40 1.5·10¹⁷, ζ48 1.2·10¹⁸, ζ60 1.7·10¹³;
rank 2: ζ51 3.6·10⁶, ζ64 9.6·10⁹, ζ68 2.8·10⁸, ζ80 3.5·10⁷, ζ96 1.5·10⁸, **ζ120 5.5·10⁵**.
Only rank 2 over ℚ(ζ120) (5 ramified, so no large factor at 5 is forced) is within reach: ≥ 6.6·10⁷ classes,
too many to enumerate here but a realistic target for random neighbour sampling with a cheap minimum filter.
The local factors at 2, 3, 5 for that genus are not yet worked out.

### 8.7 Rank 2 over ℤ[ζ120] (23 Dec 2026): first sampling, negative

Tools: `etype/cyc.py` (Kneser neighbours at degree-one primes of ℤ[ζ_m] computed from the trace form and the
matrix of ζ only), `scripts/z120_start.py`, `scripts/z120_walk.py`.

- Rank-1 lattices (ideal lattices of ℚ(ζ120), rank 32, det 5¹⁶): of the 25 ideals C with C·C̄ = (5) only one
  gives any; best (min 8, kissing 21600), also (min 4, kissing 480). `results/z120_rank1.json`.
- Starts for rank 2 (rank 64, det 5³², even, ζ120 acting; both checked): I ⊥ I for the min-8 ideal lattice,
  and E8 ⊗_ℤ B8 with ζ8 ⊗ ζ15 (min 8).
- Four annealed walks at the primes above 241, score = BKZ-40 upper bound for the minimum (BKZ-60 above 12;
  BKZ-20 is unreliable here, it reports 16 where BKZ-30 finds 12). About 9 s per neighbour.
  After ≥ 200 neighbours: **every lattice has min ≤ 12**, almost all exactly "12 found", none at 14.
- This matches the Siegel mean: the expected number of vectors of norm ≤ N in this genus is
  V₆₄·N³²/5¹⁶, i.e. about 20 for N = 10, 6.9·10³ for N = 12 (58 orbits of ζ120), 6.9·10⁷ for N = 16.
  A generic member therefore has min 12 with dozens of orbits of minimal vectors; min 14 already needs a
  10⁻²⁵-type deviation, and the genus has only about 10⁸ classes. Random or annealed sampling cannot reach
  18 here; only a lattice with much larger symmetry could, and then it should be built directly.

Stop rule applied: sampling in this genus is closed. What remains for rank 64 is a construction with a large
prescribed group (quaternionic / group-theoretic, as for the known extremal lattices), not a genus search.

### 8.8 C2, rank 96: E8 ⊗_{O_K} J12 (23 Dec 2026), first pass

`scripts/c2.py d`: E = E8 with O_K-structure (ideal lattices over K(ζ5), K(ζ8), K(ζ12), all O_K-classes by
qfisom), J = Hermitian unimodular of O_K-rank 12 (ideal lattices over K(ζ_m), φ(m) = 12, and over
ℚ(ζ_m) ⊃ K, φ(m) = 24; ℤ-rank 24, det d¹², ℤ-min ≥ 10). Every product is checked even unimodular of rank 96
and attacked by BKZ-60 with no early stop; vectors recomputed with Python integers.

| d | E8-structures | J with ℤ-min ≥ 10 | pairs screened | shortest found |
|---|---|---|---|---|
| 15 | 5 | 1 | 5 | 8 (all) |
| 19 | 5 | 29 | 145 (all) | 4, 6, 8 |
| 23 | 9 | 95 | 855 (all) | 4 (45), 6 (281), 8 (526); three BKZ-60 results of 10, all killed below |
| 35 | 7 | 3 | 21 (all) | 4, 6, 8 |
| 39 | 10 | 22 | 220 (all) | 4 (180), 6, 8 |
| 20, 24, 31, 47 | | 0 (none, or every degree-24 bnfinit timed out) | 0 | |

**C2 first pass complete: 1546 products, no survivor.** No product reaches 10; the split norm (= ℤ-min of J, 10–16) is never the obstruction. This is the
rank-88 pattern pushed one step too far: there the same construction gives 8, which is extremal at 88;
at 96 it stays at ≤ 8 although J is denser. Larger d makes it worse (d = 39: norm 4 in 82 % of the pairs),
in line with §8.1 (small O_K-sections of E8 when d grows).

### 8.9 C3, rank 96: A2 ⊗ P48 — the d = 11 case is dead by a split vector

Over ℤ[(1+√−11)/2] the only rank-2 Hermitian unimodular brick with hmin 2 is T = [[2, η], [η̄, 2]], and the
O_K-structure on P48n is P ⊗ T (Coulangeon–Nebe, P a Leech structure). So T ⊗ P48n ≅ P ⊗ (T ⊗ T).
Computed: T ⊗ T is a rank-8 lattice of det 11⁴ with **min 4** (12 minimal vectors), i.e. hmin(T ⊗ T) = 2.
With hmin(P) = 2 the split vector p ⊗ w has Hermitian norm 4, ℤ-norm **8 < 10**: every T ⊗ P48n is dead,
with no search. C3 needs a P48 with an O_K-structure that is not of the form P ⊗ T (P48p, P48q, P48m, or
P48n over another field), together with a brick A with hmin(A ⊗ A-type sections) large.

**The three d = 23 BKZ "survivors" (killed).** K(ζ8)#0, K(ζ12)#0 and K(ζ12)#2 ⊗ J with J = K(ζ28)#14 (ℤ-min 12,
kissing 280) gave 10 under BKZ-60. The first two E8-structures are O_K-isometric to K(ζ5)#1, the third to K(ζ5)#2 (qfisom on
[G, G(2J−1)]), and K(ζ5)#1 ⊗ J, K(ζ5)#2 ⊗ J have norm-8 vectors. `scripts/c2_transfer.py` moves it along U ⊗ 1, checks membership in
HNF(P)/d of each target and recomputes the norm: 8 for all three (`results/c2_transfer_d23.jsonl`).
Two lessons: the nine E8-structures over ℚ(√−23) fall into only a few O_K-classes (deduplicate across
fields, and against the conjugate structure), and BKZ-60 at rank 96 misses norm-8 vectors in two of three
copies of the same lattice, so a BKZ value of 10 means nothing without a section or isometry argument.

### 8.10 Mordell–Weil lattices; MW128 and its dual (23 Dec 2026, in progress)

Record lattices below 100 (Nebe–Sloane table via search snippets; Chen arXiv:1110.1950): the Mordell–Weil
family y² = x³ + t^{p+1} + 1 (p ≡ 2 mod 3; rank 2p−2, min (p+1)/3, det p^{(p−5)/3}) gives γ/√n = 0.83 (56),
0.90 (80), 0.93 (92), 0.96 (104); Γ72 gives 0.94. No known lattice below 100 has γ ≥ √n, so none can be a
witness: γ(L)γ(L*) ≤ γ_record² < n. Above 100 the first crossing is **MW128** (Elkies, arXiv:math/0011171):
rank 128, even, det 2^120, min 22, γ = 11.49 > √128 = 11.31. It is a witness iff min(L*) ≥ 128/22 = 5.82.

Construction (`gp/mw128.gp`, `scripts/mw128_build.py`): E: y² + y = x³ + t^65 + a6 over F_4096(t), height
= deg x; Elkies' minimal point (stabiliser of order 24) and its images under t ↦ ζt, t ↦ t + b (with
y ↦ y + g_b), the 24 automorphisms of E0. 220 minimal points span a lattice of **rank 128, even, det 2^120**:
exactly MW128. Generator matrices (order 65, 3, translations, E0-automorphisms, and the isogeny φ with
φ² = −2, φᵀGφ = 2G) in `results/mw128_gens.json`.

Dual: L*/L ≅ (ℤ/2)^72 × (ℤ/4)^24. φ (= π, π² = −2) preserves L*, and as a ℤ[π]-module
L*/L ≅ (ℤ[π]/π²)^36 ⊕ (ℤ[π]/π⁴)^12 (|ker π^k| = 2^48, 2^96, 2^108, 2^120). Norms of L* lie in ½ℤ.
- **Proved:** the 2^96 classes killed by 2 (u with 2u ∈ L) have u·u ≥ 6: the radical of G mod 2 has all norms
  ≡ 0 mod 4, so |2u|² ≥ 24.
- **Open:** the classes of order 4 (from the 12 summands ℤ[π]/π⁴). One vector of norm 5.5 there would give
  min(L)·min(L*) = 121 < 128 and kill the witness; min L* = 6 gives 132 > 128 and makes **MW128 non-E-type**.
- Evidence so far, all ≥ 6 (`scripts/mw128_analyse.py`, `mw128_survey2.py`, `mw128_probe.py`, exact
  Fincke–Pohst): L*^{⟨s13⟩} = √13·E8 (min 26); L*^{⟨s5⟩} = (5/2)·Leech (min 10, 196560 vectors);
  translation subgroups of order 4: rank 32, min 8; Galois σ (order 24 on L, σ^12 = −1; new generator
  `aut_gal`) times E0-automorphisms, scalings and translations: fixed ranks 6–32 with exact minima
  12, 12, 15, 9, 8, 8, 7, 7, 7, 6, 6, 6 and no vector of norm ≤ 5.5. Norm 6 occurs (several rank-32 fixed
  sublattices), so min L* ∈ {5.5, 6}.
- BKZ cannot settle it: reaching norm 5.5 in L* (Gaussian heuristic ≈ 4.3) needs root-Hermite factor ≈ 1.009,
  i.e. block size ~110; BKZ-60 on 4L* gets only to 8. Similarly BKZ does not rediscover min L = 22.
  A G6K pump (sieve around dim 110) would decide the "find a 5.5 vector" side heuristically; not installed here.
  A proof of min L* ≥ 6 needs theory (e.g. the O-Hermitian structure M = Hom(Jac C, E0), O = End E0).

### 8.11 Attempted proof of min(MW128*) ≥ 6 (not achieved)

Setting: L = E(K), ĥ(P) = 2χ + 2(P·O) = 22 + 2(P·O) (χ = 11, no reducible fibres), so
⟨P,Q⟩ = 11 + P·O + Q·O − P·Q. Layers L ⊂ L₂ ⊂ L₃ ⊂ L₄ = L*, L_k = L* ∩ π^{-k}L, π = φ, π² = −2,
πᵗ = −π, indices 2^96, 2^12, 2^12 (checked in PARI).

Proved (exact computation plus a two-line argument):
1. L₂ = L* ∩ ½L: norms are integers and ≥ 6, because 2L₂ = rad(G mod 2) has all norms ≡ 0 mod 4 and ≥ 22.
2. L₃: norms are integers (its Gram matrix has integral diagonal and half-integral off-diagonal entries), and
   |u|² = |πu|²/2 ≥ 3 since πu ∈ L₂. So only |u|² ∈ {3, 4, 5} remains to be excluded there.
3. L* \ L₃: norms lie in ½ℤ (all four residues mod 2 occur), and the only available bound is |u|² = |4u|²/16 ≥ 1.5.

Equivalent geometric statement: min L* ≥ 6 ⇔ every 0 ≠ W ∈ 4L* = {W ∈ L : ⟨W,Q⟩ ≡ 0 mod 4 ∀Q} has W·O ≥ 37,
where 4L* membership means W·Q ≡ 11 + W·O (mod 4) for every minimal (polynomial) section Q.
Equivalently in the quaternionic model M = Hom(Jac C, E0), h(f,g) = f∘ĝ ∈ O = End E0, ⟨f,g⟩ = ½Trd h(f,g):
L* = π·M^# (M^# = Hermitian dual over O) and min L* ≥ 6 ⇔ h(g,g) ≥ 3 on M^# \ 0.

Why the standard routes fail:
- Congruences alone cannot do it: the strongest are |4u|² ≡ 0 mod 8 and the parities above; a lower bound of
  the right size has to come from geometry, as ĥ ≥ 22 does for L.
- No element α ∈ O maps L* into L with nrd α < 4. One would give min L* ≥ 22/nrd α ≥ 7.3, contradicting the
  norm-6 vectors that exist. The annihilator of L*/L is exactly P⁴ = 4O.
- If Jac C were superspecial (≅ E0^32), M would be O-unimodular. It is not (det 2^120 ≠ 2^64), so M^# has no
  ready-made description.

Stakes: if min L* = 6, the centre density of L* is 3^64/2^4 = 2^97.438, which is *higher* than MW128's
11^64/2^124 = 2^97.404. So L* would be the densest known 128-dimensional lattice, as far as the tables I know
go. That makes a cheap proof unlikely, and min L* = 5.5 (centre density 2^89.4) a priori more plausible, though
every exact probe so far found ≥ 6.

### 8.12 Quaternionic route: Barnes–Wall frame, exact reformulation, rigorous partial bounds (23 Dec 2026)

**Structure (verified).** The translations t ↦ t+b (with y ↦ y + g_b) generate an *extraspecial group
E = 2^{1+12}_−* acting on MW128: all commutators and squares are ±1, the commutator form has rank 12, and there are 2016
singular vectors (minus type). E commutes with O = End(E0) (the 24 units and φ = π). The faithful part of ℚ[E]
is M₃₂(B) with B = B_{2,∞}, so L⊗ℚ is its simple module and the commutant is exactly B ⊇ O. MW128 is thus a lattice in
the **quaternionic Barnes–Wall representation** (2^{1+10}_+ on ℝ^32 tensor Q8 on ℍ). At odd primes such
lattices are unique up to scaling, so everything is 2-adic glue (`scripts/mw128_frame.py`).

**Frame.** A totally singular 2^5 ⊂ E gives 32 orthogonal quaternionic lines V_χ (χ ∈ F₂⁵). In each line
Λ_χ = p_χ(L*) ≅ O with norm nrd/16 (min 1/16, det 2^{-18}), and L* ∩ V_χ = π⁷Λ_χ (min 8). Hence
L* = { x ∈ O^32 : x mod π⁷ ∈ C } with |x|² = (1/16)Σ nrd(x_χ), for one O-code C ⊂ (O/π⁷)^32. Since nrd mod 16
depends only on x mod π⁷, this gives the **exact formula**

  min L* = min( 8, (1/16) · min_{0≠c∈C} Σ_χ μ(c_χ) ),  μ(r) = least nrd in the residue class r.

So min L* ≥ 6 ⇔ no nonzero codeword of C has μ-weight ≤ 88. (Most unit residues mod π⁷ have μ ≥ 17: O has only
~2000 elements of nrd ≤ 15, against 12288 unit classes.)

**Rigorous bounds from the frame** (`scripts/mw128_treebound.py`: recursive (u | u+πv)-type bound along a binary
tree on χ; z(T,S) ≥ min(z(H,S∖H′), z(H′,S∖H), z(H,S)+z(H′,S)); all exact integer linear algebra):
- Full tree down to rank-4 leaves: min L ≥ 8 (true value 22) and min L* ≥ 2.
- Exact rank-32 blocks (8 coordinates): L* ∩ V_T has min ≥ 6 for each block T (proved). But the projections of L*
  onto blocks have min 2 (onto 16 coordinates) and 1/2 (onto 8). The mixed case stays weak, and the bound is 2.

**Diagnosis.** The frame and 2-adic code structure determine L* exactly, but they do not *see* the minimum:
the same method cannot even recover min L = 22, which geometry gives at once (ĥ = 22 + 2(P·O)). A proof of
min L* ≥ 6 therefore needs a geometric description of L* rather than a 2-adic one. The quaternionic model
supplies a candidate (derived, not independently checked): with Z = ∩ ker(J → E0) = ker(J → E0^32), a 2-group
scheme of order 2^46 killed by π⁵, a point W ∈ L lies in 4L* iff the cover c : C → E0 satisfies
c*(E0[π⁵]) ⊂ Z. Then min L* ≥ 6 ⇔ every such cover has degree ≥ 96. Next steps, if pursued:
(a) compute the Dieudonné module of Jac(C) (Cartier operator on u² + u = t^65) to make Z explicit and look for a
height formula for such covers; (b) attack the μ-weighted problem for C directly, using its invariance under
E/A, the scalings, and right multiplication by the quaternion units.

### 8.13 Dieudonné-module route (23 Dec 2026): complete 2-adic theory from the curve; archimedean step open

**Dieudonné module of J = Jac C** (`scripts/mw128_dieudonne.py`). The eigenbasis e_w (w ∈ ℤ/65∖0) for t ↦ ζt has
holomorphic weights S = {1..32}, and F e_w = p^{[w∈S]}·unit·e_{2w}. The ×2-orbits are four of length 12 (Φ65,
from 1, 3, 7, 11), one of length 12 (Φ13) and one of length 4 (Φ5); each orbit has half its weights holomorphic,
so J is supersingular. The largest superspecial submodule is D′ = ⊕ p^{a_w} W e_w, with the a_w forced by
FD′ = VD′. Its colength is **log₂|Z| = 46**, where Z = ker(J → E0^32), with orbit lengths 15, 9, 9, 9, 3, 1.
This matches the prediction from det MW128 = 2^120 (Nrd H′ = |Z|² = 2^92) and so independently confirms the
quaternionic model. Z is deepest at a single eigenline (weight 64, a = 3).

**Geometric dictionary.** For P ∈ L let E″ ⊂ J be the elliptic curve P†(E0). Then Z ∩ E″ = E″[π^j] with
j = j(P) ∈ {1..5}, and j(P) ≥ j ⇔ P ∈ π^{j−1}L*. Hence

  min L* = min over P of ĥ(P) / 2^{j(P)−1}.

j ≥ 1 always holds: every elliptic curve in J meets Z, which is the geometric reason the heights are even.
- **Proved:** j ≤ 2 gives ĥ/2^{j−1} ≥ 11, and j = 3 gives ≥ 6 (mod-4 argument).
- **Open:** j = 4 needs ĥ ≥ 48, i.e. no P ∈ π³L* with ĥ ∈ {24, 32, 40}. j = 5 needs ĥ ≥ 96, i.e. no P ∈ 4L* with
  ĥ ≤ 88. Equivalently, a curve E″ with |Z ∩ E″| = 16 has Θ·E″ ≥ 48, and one with |Z ∩ E″| = 32 has Θ·E″ ≥ 96.

**Forced divisibility** (`scripts/mw128_depth.py`). A map ψ = P† gives π-valuations v_w of ψ*(e_w) with
v_{2w} = v_w + 1 − 2s_w, and depth j means v_w ≥ j − 2a_w. So depth j forces the orbit-o piece of P into
π^{t_o(j)}:

  j:            1  2  3  4  5
  Φ65 orbit 1:  0  0  0  0  0
  Φ65 orbit 3:  0  0  0  1  2      (orbit 7 and Φ13: the same)
  Φ65 orbit 11: 0  1  2  3  4      (Φ5: the same)

These predict log₂[L : L ∩ π^{j−1}L*] = 0, 16, 32, 84, 136, and **all five match** the lattice computation
exactly. The curve alone determines the entire 2-adic structure of MW128 and its dual.

**Ideal-lattice structure.** φ commutes with the scalings, so L⊗ℚ = K65 ⊕ K13 ⊕ K5 with K_d = ℚ(ζ_d, √−2) (CM,
degrees 96, 24, 8), each one-dimensional. MW128 is a glue of three ideal lattices, glued only at 5 and 13
(2-adically it is an orthogonal sum): L ∩ V13 = √10·Leech (min 40), L ∩ V5 = √13·E8 (min 26), plus a degree-96
ideal lattice N = L ∩ V65. Depth 5 is the prime-ideal condition 𝔓₃²𝔓₇²𝔓₁₁⁴ on the N-component (𝔓₁ unconstrained),
together with π² and π⁴ on the Leech and E8 components.

**De Rham form of depth ≥ 2.** It says c*H¹_dR(E0) ⊂ span{e_u : a_{−u} ≥ 1}. For c*ω = dx(t) this kills only
the t²², t²⁶, t³⁰ terms. The real condition is on c*η (classes of weights 33–64), which may use only weights
{33, 34, 35, 36, 37, 41, 45, 49, 50, 51, 53, 57, 61}. Depth 4–5 needs the same at W₂/W₃ precision
(de Rham–Witt), i.e. conditions on Witt lifts of x(t).

**Why this is still not a proof.** The depth condition differs across the four primes above 2 in ℚ(ζ65). Each
of them is fixed by complex conjugation, so no similitude realises it (only π^k does), and there is no scaling
argument. AM–GM on the degree-96 ideal lattice gives only γ ≥ 96/rd(K65) ≈ 96/99. The small pieces contribute
little (|P13|² ≥ 6.4, |P5|² ≥ 2.5 at depth 5), because their projections are small (min 8/5 and 2/13; glue at
5 and 13). The missing ingredient is a *height formula sensitive to depth*: from the Witt-lift conditions on
x(t), show that a depth-4 or depth-5 point has many poles (P·O ≥ 13, resp. ≥ 37, since ĥ = 22 + 2 P·O).

### 8.14 Witt-lift / Selmer step (23 Dec 2026): depth in Elkies' coordinates, and a first archimedean exclusion

**Depth in Selmer coordinates** (`scripts/mw128_selmer.py`). In Elkies' coordinates of L/πL ≅ Sel_φ (the
coefficients x₁, x₅, x₉, x₁₃, x₁₇, x₂₁ of t^1, …, t^21 in x(P); the per-coefficient ranks 12, 12, 12, 4, 12, 12
reproduce his x₁₃ ∈ F₁₆), the images D_j of L_j = L ∩ π^{j−1}L* are:
- depth ≥ 2 (= depth ≥ 3): x₁₃ = x₂₁ = 0 (dimension 48);
- depth ≥ 4 (= depth ≥ 5): only x₁ ≠ 0 (dimension 12, one F₄₀₉₆-line, the "c·t" classes).

(The odd t^{3 mod 4} terms of x carry no extra Selmer information.) Translations fix D₄ pointwise mod πL
(`scripts/mw128_schur_check.py`, exact).

**Reduction by φ.** If P = πQ then depth P = depth Q + 1 and ĥ(P) = 2ĥ(Q). From the proved bound
B₃ = 24 (depth 3 ⇒ ĥ ≥ 24), induction disposes of all π-divisible deep points: depth 4 ⇒ ĥ ≥ 48, then depth 5 ⇒ ĥ ≥ 96.
**Only deep points with P ∉ πL remain, and their Selmer class is c·t (c ∈ F₄₀₉₆^×).**

**Frame identity.** E = 2^{1+12}_− acts irreducibly on ℝ^128 with commutant ℍ, and ℍ acts by similitudes of
norm nrd. Schur orthogonality then gives, exactly (and checked numerically),
  Σ_{b ∈ F₄₀₉₆} ⟨τ_b v, v⟩² = 32 |v|⁴  (one lift τ_b per translation).

**Theorem (new, rigorous): no point of depth ≥ 4 has height 24**, i.e. no dual vector in L₃ ∖ L₂ has norm 3.
Proof:
- If P = πQ, then ĥ(Q) = 12 < 22, which is impossible.
- Otherwise τ_bP ≡ ±P mod πL, so Q_b^± = π^{-1}(P ∓ τ_bP) are depth-3 points with ĥ = h ∓ c_b, where
  c_b = ⟨τ_bP, P⟩. Each is 0 or ≥ 24, so for h = 24 we get c_b ∈ {0, ±24}.
- The identity gives exactly 32 translations with τ_bP = ±P. They form a 5-dimensional W, so x(P) ∈ k(ℓ_W)
  with deg ℓ_W = 32.
- Finite poles come in free W-orbits, giving ĥ ≥ 22 + 2·32. A polynomial x has ĥ = deg x ∈ 32ℤ (and constant x
  is impossible because t^65 is not Artin–Schreier). Hence ĥ ≠ 24.

The same argument shows that, *if* depth 4 ⇒ ĥ ≥ 48, there is no depth-5 point of height 48.

**Status of min L* ≥ 6** (u = π^{1−j}P, |u|² = ĥ(P)/2^{j−1}):
- Proved: all of L₂; on L₃ the value 3 is excluded; on L* ∖ L₃ the values 1.5 and 3 (the latter conditionally,
  given the open depth-4 cases).
- Still open: depth-4 points P ∉ πL of height 32 or 40 (norms 4 and 5 on L₃), and depth-5 points P ∉ πL of
  height 56–88 (norms 3.5–5.5 on L* ∖ L₃).

In the open cases the frame identity alone is satisfiable: non-fixing b need only |c_b| ≤ h − B, and
Σ c_b² = 32h² can be met by many small c_b. Closing them needs a second invariant: for example the action of
translations on the depth-3 classes of the Q_b (D₂ is 48-dimensional and not translation-fixed), or an explicit
analysis of points with Selmer class c·t (x ≡ c·t modulo Elkies' equivalence) via the Artin–Schreier canonical form
of x³ + t^65 + a6.

### 8.15 The class-c·t points (23 Dec 2026): structure theorem, and depth 4 at height 32 excluded

The Selmer class of P is x(P) mod K² (additive, checked). Including every odd coefficient
(t¹, t³, …, t²¹) confirms that the deep classes D₄ = D₅ are **exactly x ≡ c·t mod K²**, with all other odd
coefficients zero. So write x = c·t + g² with g ∈ K and c ≠ 0, and put the curve in the form
v² + v = g³ + ctg + ctg⁴ + c³t³ + t⁶⁵ + a₆ (y = g³ + ctg + v).

**Structure theorem** (local Artin–Schreier reduction; rigorous):
1. *At ∞.* g has a pole of order exactly 16, with g₁₆⁴ = 1/c. Otherwise the odd term t^{4d+1} (d = −ord_∞ g ≥ 17)
   or t⁶⁵ (d ≤ 15) cannot be cancelled. The contribution to P·O at ∞ is 5.
2. *At finite poles.* Every pole of g is simple: for e ≥ 2 the s^{1−4e} term of c·s·g⁴ is uncancelled. Every
   residue is exactly 1/c (the s⁻³ condition r³ + c r⁴ = 0). So g = p(t) + c⁻¹·D′/D, with D squarefree of degree n.
3. **ĥ(P) = 32 + 2n.** In particular every non-π-divisible point of depth ≥ 4 has ĥ ≥ 32.
4. *Support of p.* At ∞, p ∈ span{t¹⁶, t¹⁰, t⁹, t⁸, t⁶, t⁵, t⁴, t², t, 1}
   (`scripts/mw128_ct_support_tail.py`). If n = 0, then p = g is **additive plus a constant**:
   g₁₆t¹⁶ + g₈t⁸ + g₄t⁴ + g₂t² + g₁t + g₀ (`scripts/mw128_ct_support.py`).
5. *Pole condition* (the s⁻¹ condition): S_i := Σ_{j≠i} 1/(t_i − t_j) satisfies S_i² = c²Ψ(t_i), with
   Ψ = p⁸ + p² + c⁴t⁴ + c·t + (p′)⁴/c⁴. Equivalently **D | (D^[2])² + c²·Ψ·(D′)²** (D^[2] = second Hasse derivative).

Items 2, 3 and 5 and the support in item 4 were checked on five points P₁ + φ(R) with 24 or 30 poles
(`gp/mw128_ct_polecheck.gp`; φ(x, y) = (x², y² + t⁶⁵ + a₆)).

**Height 32 (n = 0), complete** (`scripts/mw128_ct32.py`, `scripts/mw128_ct32_depth.py`, results/mw128_ct32.json):
- E₃₃ and E₁₇ give g₁ and g₂; E₉ and E₁ are F₂-affine in g₄ and g₀; E₅, E₃ and Tr(g₀³) = 1 are tests.
- One g₁₆ per orbit of μ₁₉₅ × Gal (6 orbits) gives 916 224 x-solutions, about 6·10⁸ in all. The Galois and
  μ₁₉₅ images g₁₆ = 2, 4 reproduce their representatives' counts.
- Translations act by x ↦ x + κ_b (κ_b additive in b). So c_b = 0 off a 32-element W, consistent with the frame
  identity. Orbits of translations and F₄-shifts give 7158 classes of 128 points each.
- **Every class has depth exactly 3.** The depth comes from exact lattice coordinates via
  ⟨P, Q⟩ = 16 − deg gcd(x_P − x_Q, y_P − y_Q) for 128 independent minimal Q, checked against `pair`.

**Theorem.** No point of depth ≥ 4 has height ≤ 32 (heights 24 and 32 are both excluded). Hence every
non-π-divisible depth-4 point has ĥ ≥ 40. On the layer L₃ of L*, norms 3 and 4 do not occur.

**Status of min L* ≥ 6.** Proved apart from:
- depth 4, height 40 (n = 4 simple poles), i.e. norm 5;
- depth 5, heights 56–88 (n = 12–28 poles), i.e. norms 3.5–5.5.

Heights 40–88 of depth ≥ 4 all have the form above with n = 4, …, 28. The next step is to enumerate n = 4:
unknowns p (10 coefficients, two fixed by E₃₃ and E₁₇) and D (degree 4), subject to the conditions at ∞
(now involving the power sums of the poles) and the divisibility in item 5.

Note: a plain BKZ-20 probe of L₄ (`scripts/mw128_L4_bkz.py`) only reaches norm 288, while L₄ contains
π³-images of minimal points at norm 176. It is not informative at the norms in question.

### 8.16 Height 40 (four poles): enumeration status (23 Dec 2026)

**Reduction at ∞** (`scripts/mw128_ct_support_tail.py`, now with the b-range bug fixed). With
p = Σ g_i t^i over i ∈ {16, 10, 9, 8, 6, 5, 4, 2, 1, 0}, tail g_{−k} = p_{k−1}/c and p_j = Σ t_i^j:
- E₄₁, E₃₇, E₂₇: g₉³ = g₁₆⁶e₁⁴, g₁₀⁴ = g₉g₁₆⁶, g₅ = g₉⁴/g₁₆⁶ (with e₁ = Σ t_i); E₂₉ and E₂₃ then hold.
- E₁₅ holds identically (it filters nothing). E₃₃: g₁ = c·g₈⁴/g₁₆².
- E₂₅, E₁₉, E₂₁ are jointly F₂-affine in (g₈, e₃, g₆, e₄), with e₂ = 0 after a translation. That leaves a
  2¹⁶-point affine space for each (g₁₆, e₁).
- E₁₇, E₁₃, E₁₁, E₉, E₇ are affine in (g₄, g₂, g₀).
- In every case found, the remaining ∞-equations, the trace and the pole divisibility then hold
  automatically.

For e₁ = 0, squarefreeness forces e₃ ≠ 0 and e₂, e₃ are translation-invariant. Every solution found has
D = t⁴ + e₃t, so the poles form an F₂-subspace.

The point is recovered from y = Y/D³ with Y² + D³Y = X³ + (t⁶⁵ + a₆)D⁶ (F₂-linear). Then
⟨P, Q⟩ = 20 − deg gcd(X − x_Q D², Y − y_Q D³), checked against `pair` (`scripts/mw128_ct40_point.py`).

**Results:**
- **e₁ = 0 branch, complete** for the 6 representatives of g₁₆ (`scripts/mw128_ct40_e10.py`,
  results/mw128_ct40_e10.json): 112 solutions (80, 8, 16, 8, 0, 0). **All have depth 2.**
- **e₁ ≠ 0 branch:** one slice done completely (g₁₆ = 11, e₁ = 3531, g₉ = 3487;
  results/mw128_ct40_slice_11_3531.json): 3 stage-1 points × 4 F₄-shifts. **All depth 2.**
  Sixteen further random slices (150 samples each) found no other hits.
- Not done: the remaining roughly 24 500 e₁ ≠ 0 slices, at about 330 core-seconds each in Python. A C port should
  bring this to hours.

**Observation (unproved):** every height-32 c·t point has depth 3, and every height-40 c·t point
found has depth 2. No parity obstruction exists: q₄ = ĥ/8 mod 2 takes both values on L₄ ∩ πL and does not descend
to D₄.

**Outlook.** Depth 5 (heights 56–88, 12–28 poles) is out of reach of this kind of enumeration. A depth criterion
on (p, D) is needed, for example from the Witt-vector (W₂/W₃) refinement of the de Rham criterion.
A cheaper test for depth ≥ 3: if P′ is a height-32 c·t point (depth 3), then depth P ≥ 3 ⇔ sel(π⁻¹(P − P′)) ∈ D₂.

### 8.17 A local depth criterion at infinity (23 Dec 2026)

Model at ∞ (s = 1/t): x′ = s²²x, y′ = s³³y, so y′² + s³³y′ = x′³ + s + a₆s⁶⁶. Let W(P) = x′/y′ ∈ k[[s]]
be the formal-group parameter.
- Class-c·t points meet O at ∞ with order 5, so v_s(W) = 5.
- Points φR (R ∈ L) have v_s(W) ≥ 11. This is checked on the 128 minimal points; it passes to all of L by
  additivity and because the index is odd.

**Formal group law.** Here a₁ = a₂ = a₄ = 0, a₃ = s³³ and a₆ = s + …. Write z₁ = W(P) and z₂ = W(φR), so
v(z₁) ≥ 5 and v(z₂) ≥ 11.
- The a₃ terms have degree 4 and valuation ≥ 59.
- The a₆ terms have degree 7 and valuation ≥ 1 + 6·5 + 11 = 42.
- Hence **F(z₁, z₂) ≡ z₁ + z₂ mod s⁴²**.

Consequently:
- Ω(R) := W(φR) mod s⁴² is an F₂-linear map L/2L → s¹¹k[s]/s⁴².
- W(P) − W(P′) = Ω(π⁻¹(P − P′)) for class-c·t points with the same c. Checked numerically on 96 pairs.

`scripts/mw128_localW.py` (argument: precision; results/mw128_localW_*.json) gives:
- rank Ω = 92 at s⁴², with ker Ω ⊂ L₄ + 2L.
- rank Ω = 128 at s⁶⁰ (not usable there, because the law is no longer additive).

`scripts/mw128_localW_struct.py` (results/mw128_localW_struct.json) locates the depth information. All ranks are
exact finite-field computations.
- **On L (testing for L₂):** Ω(L₂) vanishes identically in the coefficients of s¹¹, s¹², s¹⁵, s¹⁶. On L these
  coefficients have rank 16, which is the codimension of (L₂ + 2L)/2L.
- **On L₂ (testing for L₃):** Ω(L₃) vanishes identically in the coefficients of s³³, s³⁵, s⁴¹. On L₂ these
  coefficients have rank 16, which is the codimension of L₃ ⊇ 2L.

For each c there is a "virtual" depth-4 point P* = P₁ + πR₀ ∈ L₄, where P₁ is a height-32 point. P* exists for all
6 representatives of g₁₆. Its value W*_c := W(P₁) + Ω(R₀) is well defined at the test exponents. For all six
representatives, **W*_c vanishes at every test exponent** (results/mw128_localW_refs.json). It is nonzero only at
s⁵, s¹³, s¹⁷, s¹⁹, s²⁰, s²¹, s²⁹, s³⁶ and s³⁷. Scaling and Galois preserve zero coefficients, so this covers every c.

**Criterion (proved modulo the finite computations above).** Let P be a class-c·t point, and expand x/y at ∞
(the s^m coefficient of W is the t^{−m−11} coefficient of x/y). Then:
- **depth P ≥ 3 ⇔ x/y has no terms in t⁻²², t⁻²³, t⁻²⁶, t⁻²⁷;**
- **depth P ≥ 4 ⇔ in addition, it has no terms in t⁻⁴⁴, t⁻⁴⁶, t⁻⁵².**

Validation against exact lattice depths (`scripts/mw128_localW_check.py`): 87 points (height-32 points of depth 3,
height-40 points of depth 2), all consistent.

**Use.**
- Depth 4 is now a system of 7·12 F₂-equations on the Laurent tail of x/y. That tail is polynomial in p and in the
  power sums of the poles, since g = p + c⁻¹Σ_k p_k t^{−k−1}. So it can be added to the AS system for any number
  of poles n, not only n = 4.
- Depth 5 is not determined by R mod 2L, because 2L ⊄ L₄. A test for it needs the first nonlinear term of the
  formal group (the a₆ term s·z₁⁶z₂ at s⁴²) or a higher-level map. That step is open.

Additional data (`scripts/mw128_ct_depthdata.py`, results/mw128_ct_depthdata*.json): for P₁ + φᵏ(Q) and
P₁ + φ(Q − τ_bQ), depth(P) = 3 when depth(R) ≥ 2 and depth(P) = 2 when depth(R) ≤ 1 (70 cases). No pole-divisor
invariant (e₁, additivity of D, factor degrees) tracks depth beyond what the criterion says.

### 8.18 Height 40 closed; min L* ≤ 6 is attained; where the problem now stands (24 Dec 2026)

**Height 40 (four poles), complete.** The C port (`c/ct40.c`, `c/ct40depth.c`, input exported by
`scripts/mw128_ct40_export.py`) ran all 24 570 slices of the e₁ ≠ 0 branch: 367 840 solutions in 91 960 F₄-classes,
**all of depth 2** (results/mw128_ct40_c.json). With the e₁ = 0 branch (§8.16), **no depth-4 point has height ≤ 40**.

**Sublattices of L\* fixed by automorphisms** (`scripts/mw128_fixed_dual.py`, `mw128_shift_group.py`,
`mw128_fixed_shift_sub.py`, `mw128_fixed64.py`):
- t ↦ ζt of order 13: fixed sublattice of L* has dimension 8, minimum 26, 240 minimal vectors (scaled E₈).
- t ↦ ζt of order 5: dimension 24, minimum 10, 196 560 minimal vectors (scaled Leech).
- The order-3 automorphism has no fixed vectors.
- The translations τ_b generate an extraspecial group 2^(1+12) on L (squares and commutators ±1;
  results/mw128_shift_group.json). For commuting sets of r translations with square +1, the fixed sublattice of L*
  has dimension 128/2^r. For r = 2, 3, 4, 5 it has minimum 8 with 146 880, 4 320, 240, 24 minimal vectors (scaled
  Barnes–Wall lattices BW₃₂, BW₁₆, E₈, D₄; results/mw128_fixed_shift_sub.json).
- r = 1 (dimension 64, det 2⁻⁴ in the L* scale): BKZ finds **vectors of norm exactly 6**, on both the +1 and the −1
  eigenlattice. They are w with π³w ∈ L: **depth-4 points of height 48** (`scripts/mw128_dual_norm6.py`).

**Consequences.**
- **min L\* ≤ 6**, so min L · min L* ≤ 132. The target min L* ≥ 6 is therefore an equality statement, and the bound
  "depth 4 needs height ≥ 48" is sharp: excluded at 32 and 40, attained at 48.
- What remains is exactly: **no depth-5 point of height 48, 56, …, 88** (8 to 28 poles).

**Assessment.**
- A Gaussian count for 4L* predicts about e^18.8 ≈ 10⁸ vectors at height 88 and 3·10⁵ at height 80, against an
  automorphism group of order about 4·10⁷. So a generic lattice of this density would have a few orbits at height 88.
  The same count would predict e^18 vectors of norm 20 in L, where there are none. The statement is plausible but
  not safe; the fixed-sublattice searches are the cheap way to refute it.
- The depth-5 criterion cannot be linear (§8.17). Even with a quadratic criterion, enumeration at 28 poles is out
  of reach, so a proof needs a structural argument, not a larger search.

### 8.19 Structural attempt at depth 5 (24 Dec 2026): a bootstrap from the depth-4 bound gives height ≥ 56

**Jordan type.** From the indices [L : L_j] = 2⁰, 2¹⁶, 2³², 2⁸⁴, 2¹³⁶: as a ℤ[π]-lattice, L = C₀ ⊕ C₂ ⊕ C₄ 2-adically,
with C_i π^i-modular of ℤ[π]-rank 16, 36, 12. The 12 is the F₂-dimension of the classes c·t.

**What is proved about depth 4** (§8.15, §8.16, §8.18 and φ-induction): every nonzero R ∈ L₄ has ĥ(R) ≥ 48, and all
norms on L₄ lie in 8ℤ (`scripts/mw128_bootstrap_check.py`).

**Bootstrap lemma.** Let W ∈ L₅ = 4L* be non-π-divisible, of height h.
- Translations fix the class of W mod πL, and 2W ∈ πL₅. So for every translation lift τ_b and both signs,
  (τ_b ∓ 1)W ∈ πL ∩ L₅ = πL₄ (checked on the 12 generators). Hence 2h ∓ 2⟨τ_bW, W⟩ is 0 or ≥ 96.
- So for every b: τ_bW = ±W, or **|⟨τ_bW, W⟩| ≤ h − 48 and ⟨τ_bW, W⟩ ∈ 8ℤ**. The same holds with τ_b replaced by
  τ_b·ε for ε ∈ Q₈ (the units ≡ 1 mod π).
- The translations form an extraspecial group 2^(1+12)_− acting irreducibly (quaternionic type) on ℝ¹²⁸. Therefore
  Σ_b ⟨τ_bW, W⟩² = 32h² over the 4096 lifts, and only the 2016 b with τ_b² = +1 contribute.
- If W has no stabiliser: 2015·(h − 48)² ≥ 31h², so h ≥ 54.8, hence **h ≥ 56**.
- If τ_bW = ±W for some b ≠ 0, W lies in a 64-dimensional eigenlattice; these are the cases of §8.18 (minimum 6 or 8
  in every sublattice of dimension ≤ 32 tested; the dimension-64 exact search is still running).

**Consequence.** A depth-5 vector of L* with trivial translation stabiliser has norm ≥ 3.5 (previously 1.5 from
congruences). Together with the proven cases: min L* ≥ 3.5 on vectors without translation stabiliser.

**Why this stops at 56.** In the same way, for a commuting set of r translations the 2^r eigen-projections of W
have norm 0 or ≥ 24, 6, 3 for r = 1, 2, 3 (from min L₄ = 48, min L₃ = 24, min L₂ ≥ 24), and for a full frame
(r = 5) the 32 projections are integers n_χ ≥ 0 with Σ n_χ = h. The uniform distribution n_χ = 2 (h = 64) satisfies
all of these, so symmetric inequalities of this kind cannot reach 96. The set of translations b with
π⁻¹(τ_b − 1)W again of depth 5 is trivial for random W ∈ L₅ (4 samples), so minimality of h gives nothing more.

**Depth in terms of (p, D)** (reading §8.17 through g = t¹⁶/ζ(1/t) + …, where W = s⁵ζ(s)):
- depth ≥ 3 ⇔ g₁₀ = g₉ = g₆ = g₅ = 0 (the s¹¹, s¹², s¹⁵, s¹⁶ coefficients of W). By the E₄₁ equation this forces
  e₁ = Σ poles = 0. Consistent with all data: every depth-3 point in results/mw128_ct_depthdata*.json has e₁ = 0;
  the height-40 solutions with e₁ = 0 have g₆ ≠ 0 and depth 2.
- depth ≥ 4 ⇔ in addition three conditions on the power sums p₁₁, p₁₃, p₁₉ of the poles (the s³³, s³⁵, s⁴¹
  coefficients).
- A depth-5 point is P₅* + πR with R ∈ L₄, and W(πR) is additive mod s⁷⁷. So W(P) mod s⁷⁷ depends only on R mod 2L:
  2⁶⁰ classes for each c. It determines about 55 power sums, hence D (Padé) when n ≤ 27. So **each class of R mod 2L
  contains at most one depth-5 point of height ≤ 86**. This is a finite search (about 2⁴⁵ classes after symmetries),
  too large to run here, but it shows the problem is finite and local at ∞.

**Dead ends checked.**
- Realising L inside Hom(Jac(Hermitian curve), E₀): the Hermitian curve U⁶⁴ + U = t⁶⁵ is not superspecial in
  characteristic 2 (Ekedahl's bound g ≤ p(p−1)/2), so that lattice is not unimodular and gives no handle on L*.
- Design-type inequalities (Venkov) give bounds near n/3 and cannot reach min L · min L* ≥ n.

**Not yet tried.** A theta-series linear programme on the pair (θ_L, θ_{L*}) in M₆₄(Γ₀(4)) (dimension 33), with the
17 known vanishing coefficients (10 for L, 6 for L* now that norms ≤ 3 are excluded without stabiliser — this needs
the stabiliser case closed first) and positivity; it could show whether norm 3.5–5.5 is forced to be empty, but with
16 free parameters that is unlikely without more exact counts.

### 8.20 Theta-series programme for (L, L*) (24 Dec 2026): set up exactly, and inconclusive

`scripts/mw128_theta_lp.py` (+ `scripts/_exact_lp.py`, an exact rational simplex).

**Setup.** θ_L = Σ_{a=0}^{32} c_a F^a E^{32−a} ∈ M₆₄(Γ₀(4)) (dimension 33), F = θ₃⁴, E = θ₂⁴/16. The three cusps give
- θ_L itself (norm 2n ↔ qⁿ);
- θ_{L*}(4τ) = (1/16) Σ c_a F^a (F/16 − E)^{32−a} (norm v ↔ q^{2v});
- A = Σ c_a (16E)^a (F/16)^{32−a} = ε·2⁻¹² Σ_{δ ∈ (L+2L*)/L} ±θ_{δ+L}, with ε = ±1 the sign of the Gauss sum of
  (−1)^{2|x|²} on L*/(L* ∩ ½L) ≅ F₂²⁴. Its constant term gives **c₀ = ε·2¹¹⁶**; the signs depend on the coset, not on
  the norm, so A gives no positivity constraint.
The formulas are validated by brute force on L = D₄(2)² (mode `toy`).
A tempting fourth series (θ of L* ∩ ½L) is *not* a function of θ_L unless all norms of L are ≡ 0 mod 4; using it gave
an inconsistent system, which is how the error was caught.

**Constraints.** θ_L: constant 1, no norms 2…20. θ_{L*}: constant 1, no norms ≤ 3 (hypothesis H6: §8.19, i.e. modulo
the translation-stabiliser cases) or no norms ≤ 5.5 (hypothesis H11 = the conjecture). All coefficients ≥ 0 up to
q⁵⁰. Exact arithmetic throughout.

**Result** (results/mw128_theta_lp_*.json):
- Without hypotheses the system is feasible (as it must be).
- Under H6 it has 14 free parameters and is feasible for both ε; the number of dual vectors of norm 3.5 can be
  anything from 0 to about 3.2·10¹⁰ (norm 4: up to 8.6·10¹⁰, norm 4.5: up to 4.2·10¹¹).
- Under H11 it is feasible for both ε, with 9 free parameters. Then the kissing number of L is at most 5.34·10¹³
  and the number of norm-6 vectors of L* at most 5.50·10¹³ (consistent with Elkies' kissing number).
- **So the theta programme cannot decide the question**: both "min L* = 6" and "short dual vectors exist" are
  compatible with modularity and positivity. It would become sharp only with about 9 further exact coefficients
  (point counts of height 24, 26, … on the surface).

### 8.21 MW128: closed for now (24 Dec 2026)

Work on MW128 is stopped at the user's request. State at closing:
- **Proved:** min L = 22; every dual vector of depth ≤ 4 has norm ≥ 6, and norm 6 is attained (depth 4, height 48).
  Depth-5 vectors without translation stabiliser have norm ≥ 3.5 (§8.19).
- **Open:** depth-5 vectors of norm 3.5–5.5 (heights 56–88), and depth-5 vectors in the 64-dimensional
  translation eigenlattices (the exact enumeration there was stopped unfinished after four hours).
- **So:** min L · min L* ∈ [77, 132]; MW128 is non-E-type iff min L* = 6, which is neither proved nor refuted.
- **Not decisive:** bootstrap/frame inequalities, design bounds, theta-series LP (§8.19, §8.20). The H0 and H6
  theta runs were stopped before writing their result files; their figures in §8.20 are from the logs.
- **Remaining route:** the finite search of §8.19 (about 2⁴⁵ classes of R mod 2L per orbit, each decided by a Padé
  computation at ∞ to order s⁷⁷), or a lattice sieve in dimension 128 on L*.

### 8.22 Density scan below rank 100 (24 Dec 2026): Nebe–Sloane table and the Mordell–Weil families

Source: the Nebe–Sloane table "Densest packings presently known" (last modified Feb 2012), pasted by the user (the
host is not reachable from this environment). `scripts/density_scan.py` → results/density_scan.json.

A witness needs min L · min L* ≥ n, so max(γ(L), γ(L*)) ≥ √n. With γ = 4δ^{2/n}:

| n | best known lattice | γ | γ/√n | density gain needed to reach √n |
|---|---|---|---|---|
| 48 | P48 | 6.000 | 0.866 | 2^10.0 |
| 54 | Elkies MW54 (char 3) | 6.013 | 0.818 | 2^15.6 |
| 56 | MW56 (Shioda, p = 29) | 6.181 | 0.826 | 2^15.4 |
| 64 | Ne64 | 6.928 | 0.866 | 2^13.3 |
| 72 | Γ72 | 8.000 | 0.943 | 2^6.1 |
| 80 | MW80 (Shioda, p = 41) | 8.02 | 0.897 | 2^12.6 |
| 84 | Chen A84 (arXiv:1110.1950) | 7.37 | 0.804 | 2^26.5 |
| 92 | MW92 (Shioda, p = 47) | 8.906 | 0.928 | 2^9.9 |
| 104 | MW104 (p = 53) | 9.772 | 0.958 | 2^6.4 |
| 116 | MW116 (p = 59) | 10.62 | 0.986 | 2^2.3 |
| 128 | MW128 | 11.49 | 1.015 | — |

- The table lists nothing between 48 and 128 except 54, 56, 64, 72, 80. The other dimensions are not gaps in our
  data; no record is listed there.
- **Mordell–Weil scan, on paper.** Shioda's family (y² = x³ + 1 + t^{p+1}, p ≡ 5 mod 6: rank 2p − 2, min (p+1)/3,
  det p^{(p−5)/3}) and Elkies' characteristic-2 family (rank 2q, q = 4^k: min (q+2)/3, det q^{(q−4)/3}) reproduce the
  table values at 56, 80, 128 and Q32's density at 32. In both, γ/√n grows monotonically with the rank
  (0.70, 0.74, 0.79, 0.83, 0.90, 0.93, 0.96, 0.99) and first exceeds 1 at rank 128. Elkies' rank-64 member is below
  Ne64 (math/0011171, introduction). Members with reducible fibres (6 ∤ p+1, or the j = 1728 quartic twists) lose
  to these: their narrow lattices have much larger determinant.
- Not checked: sub-families t^m with m a proper divisor of q+1 for a prime power q (determinant not computed; the
  expected exponent scales with q, which makes them worse than the prime case), and non-isotrivial Delsarte
  surfaces.
- **Conclusion.** No known lattice below rank 100 is within a factor 2⁶ in density of a witness. The smallest gap is
  rank 72, then rank 92 and rank 48.

### 8.23 Rank 72: group-invariant twist families (24 Dec 2026)

**Target.** min L · min L* ≥ 72 (Γ72 gives 64). For a Hermitian tensor A ⊗ B over an imaginary quadratic order with A
unimodular of Hermitian minimum h, the split vectors alone require h² · min(B) min(B*) ≥ 72. With the Barnes lattice
(h = 2) this needs min(B) min(B*) ≥ 18 in rank 24, above the Leech value 16; so no lattice Barnes ⊗ B is a witness, at any
level.

**Twist families.** If a group G acts on ℚ⁷² irreducibly and the centre of End_G contains a totally real field F ≠ ℚ,
every G-lattice M carries the forms Tr(a·h), a ∈ F totally positive. The dual of (M, a) is (M#, 1/a), so the family is
closed under duality, and it contains lattices of many levels. Scaling a by s ≥ 1 in one embedding and 1/s in the
other changes min L · min L* by at most s², which turns a finite sample into a bound for the whole real family.

1. **SL₂(37), rank 72 = 2(p − 1)** (Nebe's cyclo-quaternionic lattices). `scripts/sl2p_build.py` builds the lattice
   from the Weil representation on odd functions on 𝔽₃₇ (W = ℚG·v, v fixed by the 4th-power torus; End_G = definite
   quaternion algebra over F = ℚ(√37)). `scripts/sl2p_classes.py` finds all G-lattice classes by neighbours at 3 and
   checks them against the Eichler mass: 2 classes, norm-1 unit groups of order 24 and 6, mass 1/12 + 1/3 = 5/12 =
   |ζ_F(−1)|/2. `scripts/sl2p_family.py` scans a with N(a) ≤ 60 (BKZ-30 upper bounds).
   - Class 1: unimodular member has min ≤ 6; best product found 45.8; bound for the whole real family 63.9.
   - Class 2: 3-modular member has min ≤ 10; best product found 48.7; bound for the whole real family 62.6.
   - **No witness in the SL₂(37) family.**
   - Control at p = 13 (rank 24, exact minima): the family contains the Leech lattice (product 16) and the extremal
     3-modular lattice of minimum 6; one class, mass 1/12.
2. **Twists of Γ72 over ℤ[ζ₁₃ + ζ₁₃⁻¹]** (`scripts/gamma72_twist.py`). Γ72 = Barnes ⊗ Leech with the Leech lattice an
   ideal lattice over ℚ(ζ₁₃, √−7) is a Hermitian ℤ[ζ₁₃]-lattice of rank 6; Gram(a) = Σ a_k G(Z^k + Z^−k).
   - Units give Γ72 back (product 64). For the 185 non-unit twists with coefficients in [−3, 3] (N(a) = 13 … 4187) the
     best product found is 48.3 (N(a) = 911); N(a) = 27 gives a 3-modular lattice with min ≤ 12 (product 48).
   - **Side finding on the control.** Of the first three Leech structures over ℚ(ζ₁₃, √−7), two give tensor minimum 6
     and one gives 8. BKZ-50 on the LLL basis of the min-6 lattices returns 8; the norm-6 vectors appear only after
     passing to an isometric copy (dual basis, or a unit twist). The script now tests 14 isometric copies before
     accepting a structure. Earlier screens that reported a kill are unaffected; a reported survivor would need this
     re-randomisation.

3. **SL₂(13), cuspidal character of degree 12** (θ of order 14; rational degree 72, End_G = quaternion algebra over
   F = ℚ(ζ₇)⁺). `scripts/sl2_13_cusp_build.py` builds M = O_F·ℤG·v (v fixed by an element of order 7) from the Weil
   representation on 𝔽₁₆₉; `scripts/sl2_13c_family.py` scans the two-parameter family on this one lattice: 88 twists
   up to unit squares, best product found 32.0, bound for the whole real family 40.5. **No witness on this
   G-lattice.**

**Not done.** (i) The other SL₂(13)-lattice classes in case 3. The representation is reducible mod 7 and mod 13, so
they are not all of the form M·I; I have not enumerated them. (ii) Other groups with a rational representation of
degree 72 (needs character tables, i.e. GAP). (iii) Twists of Γ72 over the degree-12 real subfield of ℚ(ζ₁₃, √−7).

**Reading.** In all three families every product found away from Γ72 itself is at most 49, against the 72 required.

### 8.24 Rank 72: screen of the GAP character table library (24–25 Dec 2026)

GAP 4.12 with the character table library is installed from the Ubuntu archive
(`apt-get install gap-core gap-libs gap-character-tables gap-primgrp …`; the ATLAS server is not reachable from here).

**List.** `gap/deg72.g` runs through all library tables of order ≤ 10¹³ and lists the faithful irreducible characters χ
with χ(1)·[ℚ(χ):ℚ]·m = 72 (m = 2 when the indicator is −1). Result: results/deg72_characters.txt, 204 entries on 180
tables. Most are local subgroups of sporadic groups. With a real twist parameter: PGL₂(17) and PGL₂(19) (degree 18 over a
real quartic field, 3 parameters), 2.L₂(13) (2 parameters; §8.23), 3 × L₂(13), 3 × L₂(17), 3 × L₂(19), 2.A₅ × A₅,
2.L₂(19).2, (A₇ × L₂(7)):2, 2⁶:(3 × A₅), 3.J₃ (degree 18 over ℚ(√5, √−3)), 6.M₂₂-related and some 3-local groups; and
73:3, 91:3 (ideal lattices of ℚ(ζ₇₃), ℚ(ζ₉₁) with 11 parameters). SL₂(37) is not in the library.

**Pipeline.** `gap/glattice.g` builds one G-lattice per character: it finds H with ⟨1_H^G, χ⟩ = m, projects ℤ[G/H] with
the central idempotent, and writes the Gram matrix, the generators and a class sum generating the centre.
`scripts/glat_family.py` forms the O_F-closure, scans the twists up to unit squares, and also tests the canonical
sublattices M ∩ p^k M*. `scripts/glat_summary.py` recomputes the bound for the real family. Driver:
`scripts/glat_batch.sh` with the groups of `gap/deg72_groups.g`.

| group, character | centre degree | best product (twists) | best product (sublattices) | bound for the real family |
|---|---|---|---|---|
| PGL₂(19), 18 | 4 | 25.3 | 22.7 | 68.2 |
| PGL₂(17), 18 | 4 | 10.8 | 22.0 | 60.4 |
| 3 × L₂(19), 18 (two characters) | 2 | 10.1, 8.4 | 16.8, 9.8 | 11.0, 9.2 |
| 3 × L₂(17), 18 | 2 | 13.2 | 13.2 | 14.5 |
| 3 × L₂(13), 12 | 3 | 9.9 | 14.8 | 11.5 |
| L₃(2) ≀ 2, 36 | 1 | 15.7 | 20.6 | — |
| 3 × J₂.2, 36 | 1 | 7.7 | 12.8 | — |
| 2.A₇, 36 | 1 | 8.4 | — | — |
| A₄ × U₄(2), 72 | 1 | 5.4 | 7.2 | — |
| Sp₄(3), 36 | 1 | 3.6 | — | — |
| S₁₀ × S₃, 72 (two characters) | 1 | 3.2 | — | — |
| L₃(8), 72 | 1 | 2.0 | — | — |

Need: 72. **Nothing is near.**

**Limits.** (i) One G-lattice per character, plus its twists and canonical sublattices. The other G-lattice classes are
not enumerated, and the lattice matters: the hand-built SL₂(37) lattices of §8.23 reach 46–49, far above anything in this
table. So this table excludes these particular lattices, not the representations. (ii) Not built: groups GAP cannot
construct without the ATLAS (3.J₃, covers of L₃(4), 3₂.U₄(3), 6.A₇, the sporadic local subgroups), SL₂(5) × A₅ and
SL₂(13) through this pipeline (the character filter found no match; not debugged), (A₇ × L₂(7)):2, S₃ × J₂.2 (too slow).
(iii) Groups outside the library.

### 8.25 Audit of §8.23–8.24 and literature (25 Dec 2026)

Independent audit: results/audit_rank72.md, scripts/audit_*.py. Literature: results/lit_rank72.md.

**Confirmed.** The lemma product(ts) ≤ (max s / min s)·product(t) (proved; 0 violations on 256 exact pairs at p = 13) and its
use in the code. SL₂(37): the group generated is SL₂(37) (order 50616, perfect, centre 2); the 18-dimensional constituent is
absolutely irreducible mod 2, 3, 19, 37 and the endomorphism order is maximal, so every G-lattice is M·I; Brandt-matrix
symmetry confirms unit counts 24 and 6; two classes. Explicit vectors: norm 6 in the unimodular member of class 1, norm 10
in the level-3 member of class 2. The p = 13 table (exact minima). The GAP/PARI conventions, CM handling, O_F-closure and
dual scaling of the glat pipeline. The Hermitian tensor statement (Barnes ⊗ B): it holds for every B because γ₂₄² = 16.

**Corrections to §8.23–8.24.**
- All "best product" figures there, apart from the p = 13 table, are products of BKZ-30 upper bounds, not exact values.
  They are loose: sublattice values of 53–58 fell to 27–32 under BKZ-45 on several copies (`scripts/glat_refine.py`).
- "3-modular member" (SL₂(37) class 2; Γ72 twist with N(a) = 27): only even, level 3, det 3³⁶ is verified.
- Γ72 control. Nebe (arXiv:1008.2862, Table 1): one of the nine ℤ[α]-structures of the Leech lattice gives minimum 8,
  eight give 6. Our structures 0 and 1 have explicit norm-6 vectors. The "14 isometric copies" test was not reliable
  (from the HNF basis all 14 return 8 on the min-6 lattices); random unimodular base changes find norm 6 in 12/12
  trials, and `scripts/gamma72_twist.py` now uses those. That structure 2 is Γ72 rests on BKZ finding nothing below 8.
- Γ72 twists: the scan identified Galois conjugates of a; only the order-2 conjugates are known to give isometric
  lattices, so up to two further lattices per listed twist were not scanned.
- `glat_family.py` stored a family bound that mixed in sublattice products (72.9 for PGL₂(19)); fixed. With the exact
  cell factor the bounds are 55.3 (PGL₂(19)) and 44.7 (PGL₂(17)).

**Literature.** No rank-72 lattice with min·min* > 64 found. Γ72 is dual strongly perfect, hence a local maximum of the
product. Golden lattices give 51–54. Extremal lattices of levels 7, 11, 14, 15, 23 do not exist in rank 72
(arXiv:2612.22402), which leaves level 7 with minimum 24 open. Generic upper bound: min·min* < 89.95.
Nebe's 1998 paper on the SL₂(p)-lattices could not be reached.

### 8.26 Rank 72: theta-series targets at prime level (25 Dec 2026)

`scripts/theta_targets72.py p` (also `validate`, `report`); results/theta_targets72.md and .json. For an even lattice L
of rank 72 and prime level p, det p^k, min L = m, min L*(p) = m', with m·m' ≥ 72p: which (k, m, m') admit theta series
for L and L*(p) in M_36(Γ₀(p), χ^k), related by the Fricke involution, with non-negative coefficients (exact LP with
certificates; coefficients to q^99). The full space is reached at every level (dimension checked against Cohen–Oesterlé).
Validated on Leech, BW16, K12, P48, Γ72 and the extremal 5-modular series.

- **p = 2 and p = 3: no triple survives. No even lattice of rank 72 and level 2 or 3 is a witness (proof).**
  Level 1 is excluded by the extremal bound (min ≤ 8).
- p = 5: three triples, each with a unique theta series: (k; m, m') = (34; 18, 20), (32; 18, 20), (36; 20, 20).
- p = 7: 11 triples; p = 11: 22; p = 13: 77. Not excluded only; existence is not claimed.

Smallest Hermite-invariant jump over Γ72 (γ = 8): about 6.5–7 %, at non-modular targets, for example
p = 5, det 5³⁴, min 18, dual min 20/5 (γ(L) = 8.42, γ(L*) = 8.55; kissing numbers 25257310000 and 50631009480),
or p = 7, det 7²⁸, min 18, dual min 28/7. The modular targets need 12–13 %.
Composite levels are not treated.

### 8.27 Rank 72: second round of the group screen (25 Dec 2026)

`gap/glattice2.g`, `gap/deg72_groups2.g`, `scripts/glat_family1.py`, `glat_sublattices1.py`, `glat_climb1.py`.

**Bug.** `Image(IsomorphismPermGroup(SL(2,q)))` returned a group of order |GL(2,q)|, so the SL₂(13) and SL₂(5) × A₅
tasks of §8.24 were run on the wrong group. `glattice2.g` checks the order and compares the character table with the
library table. Sp₄(3) and 2.A₇ of §8.24 were not affected. Second bug: a CM centre whose class sum is purely imaginary
was read as ℚ (fixed in `glat_family.py`); the §8.24 entries had the right centre degrees.

Products are BKZ-30 upper bounds; "lattices" = base lattice plus depth-1 sublattices scanned.

| group | character | real centre degree | lattices | best (twists) | best (sublattices) | refined |
|---|---|---|---|---|---|---|
| 4₂.L₃(4) | 36 | 1 | 25 + climb | 18.0 | 36.0 (unimodular, min ≤ 6) | – |
| 2.L₂(13) | 12 | 3 | 1 | 36.9 | – | 24.6 |
| 3^(1+4):4A₅ | 36 | 2 | 13 | 20.0 | 33.6 | – |
| perfect group of order 29160 | 18 | 2 | 20 | 32.0 | 30.3 | 28.4 |
| 6.L₃(4) | 36 | 1 | 32 + climb | 12.0 | 32.0 | – |
| 2.L₂(19).2 | 18 | 2 | 34 | 28.4 | 28.4 | – |
| (A₇ × L₂(7)):2 | 36 | 2 | 25 | 11.8 | 13.7 | – |
| isoclinic L₂(13).2 × 2 | 12 | 3 | 1 | 11.1 | – | – |
| 2.A₅ × A₅ | 18 | 2 | 44 | 2.0 | 8.0 | – |
| 2⁶:(3 × A₅), two classes | 36 | 2 | 63, 57 | 2.4 | 6.4 | – |

Need 72; nothing above 40. Not done: 2.A₇ × 3, 4∘2.A₇, 6.A₇ (no subgroup with a one-dimensional fixed space; probably
Schur index 2, so the entries of deg72_characters.txt with indicator 0 may be spurious); the parameter-free groups
A₆ × PΓL₂(8), S₄ × U₄(2).2, 3⁵:U₄(2), 2.U₄(2).2, S₃ × J₂.2; 3².3^(1+2):8; everything needing the ATLAS. Several
sublattice scans were cut by a time cap (2.L₂(19).2 at p = 19 has 362 sublattices, none scanned).

### 8.28 Rank 72: all SL₂(13)-lattices of the cuspidal representation (25 Dec 2026)

`scripts/sl2_13c_classes.py`, `sl2_13c_dual.py`, `sl2_13c_scan.py`, `sl2_13c_pool.py`, `gap/sl2_13c_local.g`;
results/sl2_13c_classes.json (28 bases), sl2_13c_dual.json, sl2_13c_pool.json.

**Structure.** End_G(M) is a maximal order in the definite quaternion algebra D over F = ℚ(ζ₇)⁺ ramified at the prime
above 7 only (trace-form discriminant 7¹⁰, 28 units of norm 1). M/pM: at 2 and 3 two copies of a simple module; at 7 a
uniserial chain (D₇ division); at 13 = 𝔮₈𝔮₇𝔮₁₀ the 𝔮₈-part is 2 × (12), the 𝔮₇-part has factors 2 and 10, the 𝔮₁₀-part
4 and 8. So besides M·I there are three local types (B, A, E) at each of 𝔮₇ and 𝔮₁₀: **9 genera, 28 classes**
(BB, BA, AB, AA: 1 each; BE, AE, EB, EA: 2 each; EE: 16). Found by 2-neighbours with an exact isomorphism test; the
Eichler mass (1/14, 1, 14) is met in each genus. Duality: BB ↔ AA, BA ↔ AB, BE ↔ AE, EB ↔ EA, EE self-dual.
The depth-1 counts of `gap/sublattices.g` (capped at 60 per prime) were not a classification.

**Pooled bound.** A vector v found at any twist, with α = h(v, v) ∈ F, gives min(N, a) ≤ Tr(a u² α) for every a and
unit u, and likewise on the dual side. This bounds the product at every real twist from the pooled vectors (no
continuity factor except the grid cell, 1.084), and is much sharper than one BKZ per twist (raw BKZ-20/30 values were 48–75).

| classes | pooled best at a sample | bound for the whole real family |
|---|---|---|
| BB (= M), BA, BE, EB and duals | 27.1 – 31.8 | 29.3 – 35.9 |
| 14 of the 16 EE classes | 36.0 (even unimodular, min ≤ 6) | ≤ 38.8 |
| EE₁₄ | 37.7 | 40.6 |
| EE₉ | 41.0 | 45.0 |

**No twist of any SL₂(13)-lattice in this representation has min·min* above 45.** The representation is closed.

### 8.29 Rank 72: automorphism types of the minimum-18 targets (26 Dec 2026)

`scripts/aut_types72.py` (2 s; all checks are asserts), results/aut_types72.md (lemmas with proofs, tables, masses).
Prime-order automorphisms σ of a target L (type q-(n_q, n_1)-s) are restricted by: index and determinant bookkeeping,
parity, the residue degree of p in ℚ(ζ_q), the norm residue symbol of the Hermitian determinant, existence of the
genus of the fixed lattice, Hermite bounds on the fixed lattice, its perp and their partners L* ∩ ℚF, L* ∩ ℚZ, and
θ_F ≡ θ_L mod q. Checked on Leech (all 16 known types survive) and Γ72 (all types allowed by Nebe survive).

- **No prime q ≥ 23 is possible for any target; no type with Hermitian rank ≤ 2 survives.** In particular 37 and 73
  are excluded, so the SL₂(37) route could never have reached these targets.
- (34; 18, 20) at p = 5: only q = 2, 3, 5 and 7-(10,12)-10. (32; 18, 20): also 13-(6,0)-0. (36; 20, 20): also
  19-(4,0)-0, 7-(12,0)-0. Level 7 (28; 18, 28): only q ≤ 7.
- Fixed-point-free genera have masses 10⁴⁷ and more: not enumerable.
- Feasible: ideal lattices over ℚ(ζ_m), m = 135, 95, 228, 252, 152, 216 — about 1.2·10⁵ lattices, **only for the
  5-modular target (36; 20, 20)**; the cheaper targets are not ideal lattices over any cyclotomic field.
  Needs class groups in degree 72 (not attempted in PARI).
All exclusions are proofs (with published Hermite bounds); for q ≤ 7 the lists are necessary conditions only.

### 8.30 Rank 72: sublattices of Γ72 at 5 and 7 (26 Dec 2026)

`scripts/g72sub_*.py`, `gap/g72sub_*.g`; results/g72sub_generators.json (7 verified generators of
Aut(Γ72) = (L₂(7) × SL₂(25)).2), g72sub_feasible.txt, g72sub_fixed.json, g72sub_summary.json, g72sub_refined.json.

**Reformulation (proved).** For (p, k) = (5, 34), (5, 32), (7, 28) the discriminant form is forced hyperbolic, so a
target L has index p^(k/2) in an even unimodular M with min ≥ 4: L = {x ∈ M : x·W ≡ 0 mod p}, W ⊂ M/pM totally
isotropic of dimension k/2, L* = M + (1/p)W. The unique p = 5 theta series are compatible with M = Γ72.

**Invariant W under subgroups of Aut(Γ72).** None for the full group or L₂(7) × SL₂(25) (M/pM = 36 + 36). An element
of order 13 excludes k = 34 and (7, 28); order 7 excludes p = 5; A₄ ≤ L₂(7) excludes all. The fixed-lattice bound
min·min* ≤ γ_r² det(F)^(2/r) excludes every product subgroup H₁ × H₂ with |H₁| even. Survivors: 40, 86, 96 pairs
of subgroup classes; maximal ones C₃ × 5²:12, C₃ × 5²:24, 7:3 × 2.S₄ (orders 900–1800).

**Search.** 2280 sublattices tested (random invariant W for every feasible pair, cyclic and module families, and
unsymmetric W). BKZ-40 upper bound for min(L) never above 12; best refined pair (min L, min L*) ≤ (10, 3.2),
product ≤ 32. Larger groups do worse.

**Counting.** From θ_Γ72 a sublattice of index 5¹⁷ expects 20 / 1.2·10⁴ / 2.6·10⁶ / 2.8·10⁸ vectors of norm
10 / 12 / 14 / 16. Min ≥ 14 is at the edge of brute force in the largest families; min 18 is not expected among
sublattices of Γ72 at all. Not done: non-product subgroups, other overlattices M (min 4 or 6), exact minima.

### 8.31 Rank 72 closed (26 Dec 2026)

The ideal-lattice enumeration of §8.29 was not run. It reaches only the 5-modular minimum-20 target (not the cheaper
ones), so it cannot settle rank 72, and it needs class groups of degree-72 cyclotomic fields: `bnfinit(polcyclo(135))`
in PARI did not finish in 280 s (4 GB stack) and no faster route to the class group was tried.
Rank 72 stops here: no witness found; best known remains Γ72 with 64.

### 8.32 Map of theta-series targets, even ranks 44–98 (25–26 Dec 2026)

`scripts/theta_targets.py` (`one n p`, `map`, `validate`, `report`); results/theta_targets_map.md and .json.
Same analysis as §8.26 for every even rank 44–98 and p ∈ {2, 3, 5, 7, 11, 13} (p = 17, 19, 23 in part). Reproduces
theta_targets72.json exactly; validated on 22 explicit small lattices and the known modular lattices.

**Proved (prime levels only, even lattices):** no witness of prime level ≤ 23 in ranks 44–54 (p = 23 only to 54).
p = 2: none in 44–92; rank 96 keeps unimodular min 10 and 2-modular min 14. p = 3: none except rank 84
(3-modular min 16), 96, 98. p = 5: none in 44–60 and 68. p = 7: none in 44–64. p = 11: none in 44–58.

**Ranking by required γ over best known γ:**

| n | cheapest target (p; k; m, m′) | required γ | best known | ratio | free parameters |
|---|---|---|---|---|---|
| 72 | (13; 21; 18, 52) | 8.519 | 8.000 (Γ72) | 1.065 | 7 |
| 92 | (7; 18; 14, 46) | 9.616 | 8.906 (MW92) | 1.080 | 1 |
| 80 | (5; 40; 20, 20) | 8.944 | 8.021 (MW80) | 1.115 | 1 |
| 64 | (5; 32; 18, 18) | 8.050 | 6.928 (Ne64) | 1.162 | 0 |
| 56 | (23; 28; 36, 36) | 7.507 | 6.181 (MW56) | 1.214 | 19 |
| 84 | (13; 14; 14, 78) | 9.200 | 7.367 | 1.249 | 3 |

Every rank from 56 up has targets within 2 % of √n, so the map does not open a cheaper rank; the order is that of
√n / (best known γ). Rank 72 was first and is closed (§8.31); **rank 92 is next**. No best-known γ on file for
ranks 46, 50, 52, 58–62, 66–70, 74–78, 82, 88, 90, 94–98. Odd ranks, composite levels, odd lattices not treated.

### 8.33 Rank 92: targets and automorphism types (26 Dec 2026)

`scripts/aut_types.py n` (generalises aut_types72.py; reproduces results/aut_types72.md byte for byte at n = 72);
results/aut_types92.md. 865 rank-92 targets at p = 5, 7, 11, 13 (56, 77, 213, 519; none at p = 2, 3); 15 unique theta
series, all at p = 5. Lemma D strengthened to odd residue degree (checked on rank-2 ℤ[ζ₃]-lattices).

- No prime 17, 19, 29–43 or 53–89 is possible for any target. q = 11, 13, 23 only with Hermitian rank ≥ 4.
- **q = 47 survives only as 47-(2,0)-0 and only for the targets with det p⁴⁶, p ∈ {5, 11, 13}** (47 targets; excluded
  at p = 7). The cheapest target (7; 18; 14, 46) admits no automorphism of order 47.
  The rank-2 ℤ[ζ₄₇] genera have masses 10^35.7 (p = 5), 10^43.6 (11), 10^45.3 (13): not enumerable.
  A search on this route must impose a group such as PSL₂(47) or 47:23.
- No target is an ideal lattice over ℚ(ζ_m), φ(m) = 92 (proved).
For q ≤ 13 and 23-(4,4)-4 the lists are necessary conditions only.

### 8.34 Rank 92: the Mordell–Weil lattice and the literature (26 Dec 2026)

results/lit_rank92.md; `scripts/r92lit_mw92_build.py`, `r92lit_mw92_overlattice.py`, `r92lit_mw92_dual.py`,
`r92lit_cyclo.py`; Gram matrix results/r92lit_mw92_gram.json.

**MW92 built explicitly** (E: y² = x³ + t⁴⁸ + 1 over F_{47²}(t)): 200 sections of height 16 span a lattice of rank 92,
even, det 47¹⁴ exactly, L*/L ≅ (ℤ/47)¹⁴; no invariant overlattice, so this is MW92 (min 16 by Shioda, γ = 8.906).
PSL₂(47) acts faithfully; L is a ℤ[ω]-lattice of rank 46.
**min L · min L* ∈ [27.2, 83.7]: MW92 is not a witness** (dual vector of norm 246/47 found and checked exactly;
lower bound from √47·L* ≅ E′(K), E′: y² = x³ + (t⁴⁸+1)⁵).

Literature: rank 88 has two extremal even unimodular lattices (Sakamoto, arXiv:2609.15633), product 64.
Cyclotomic ideal lattices of degree 92 (ℚ(ζ₁₄₁), ℚ(ζ₁₈₈)): product < 92 near the balanced form, the rest of the
principal family and non-principal classes open (and §8.33 shows no target is such a lattice).

### 8.35 Rank 92: PSL₂(47)-lattices (26 Dec 2026)

Summary: results/r92_psl2_47.md; code gap/r92_*.g, scripts/r92_*.py; data results/r92_poolF.json,
r92_iso_{pool,th4,th6,th8}.json, r92_mw92_fixed.json; character screen results/r92_deg92_screen.txt.

- Representations (exact GAP character tables): the order-47 element has no fixed vector, so only the degree-46
  θ_k and ψ = 23 + 23′ occur. All θ_k have Frobenius–Schur indicator +1 and Schur index 1 (multiplicity 1 in
  Ind_{D48}(±1)). Rational 92-dim modules: V_√2 = θ₃+θ₉, V_√3 = θ₂+θ₁₀, 2θ₄, 2θ₆, 2θ₈ (End M₂(ℚ)), 2ψ
  (End M₂(ℚ(√−47))), mixed sums. SL₂(47) has no faithful 92-dim rational representation; the PGL₂(47) ones restrict
  to 2θ₄, 2θ₆. No quaternion endomorphism algebra.
- Classification (MeatAxe at 2, 3, 23, 47; class number 1): V_√3 4 classes, V_√2 8, 2θ₄ 9, 2θ₆ 9, 2θ₈ 3.
  On V_√d, 47 always divides det (duality swaps the local types at 𝔭 | 47), so det p⁴⁶ needs 2θ_k with type E at 47.
  It occurs: class 2θ₄ (P0, E) with S = [[47,18],[18,7]]/47, [[47,6],[6,1]]/47, [[47,9],[9,2]]/47 gives even
  lattices of det 5⁴⁶, 11⁴⁶, 13⁴⁶, discriminant (ℤ/p)⁴⁶ (re-run and confirmed: `r92_det_check.py th4 P0,E`).
- MW92 is the class (E, P1) of 2θ₄ (explicit U₂(47) action, `r92_mw92_action.py`). Its C₃-fixed sublattice gives an
  exact dual vector of norm 182/47, so min·min* ≤ 16·182/47 = 61.96 (improves 83.7; re-run and confirmed).
- Rigorous upper bounds on min·min* over every invariant form (exact vectors, pooled over the twist family /
  a Γ₀(N) fundamental domain with cell factors; sandwich bounds from exact rank-46 minima):
  V_√3 ≤ 32.7; V_√2 ≤ 40.9; 2θ₄ ≤ 70.03 (worst class (E, E)), det-p⁴⁶ class (P0, E) ≤ 52.8, MW92's class ≤ 62.6;
  2θ₆ ≤ 58.0; 2θ₈ ≤ 55.4; θ_a⊕θ_b ≤ 62.6 (glue argument only, not computed).
- Not done: 2ψ (Hermitian over ℚ(√−47), class number 5) and θ_a⊕ψ.

Conclusion: no PSL₂(47)-invariant lattice in the treated modules comes within 20% of a witness (needs 92, max 70).
Together with §8.33 (order 47 forces det p⁴⁶), order-47 symmetry is essentially excluded at rank 92 except for
the untreated 2ψ / θ⊕ψ modules. Remaining rank-92 targets have no automorphism of order 47; the cheapest is
(7; 18; 14, 46).

**Rank 92 closed (26 Dec 2026), at the user's decision.** No witness. The 2ψ/θ⊕ψ modules and the
symmetry-free target (7; 18; 14, 46) are left open.

### 8.36 Rank 80: multi-agent attack (26 Dec 2026)

Three agents: targets/automorphism types, Mordell–Weil/literature, group lattices. **No witness.**

- **Targets** (results/r80_targets.md, r80_theta_n80_p{17,19}.json; fast mode, exact LP certificates):
  p = 17: 284 targets (cheapest (17; 34; 30, 46), 1.0086·√80); p = 19: 169 ((19; 22; 20, 76), 1.0050·√80);
  p = 23: k ≤ 8 no target (proof), k = 10–40 not run (hours). Cheapest overall stays (5; 40; 20, 20), γ = √80.
- **Automorphism types** (results/aut_types80.md, scripts/r80_aut_types.py; aut_types.py unchanged, rank-72 output
  re-checked byte for byte): over 743 targets the primes q ≥ 11 that can occur are only 11, 13, 17, 41.
  q = 41 only as 41-(2,0)-0 for (5; 40; 20, 20) and (5; 40; 22, 22); genus masses ≥ 10^14.5 (not enumerable).
  q = 17 only as 17-(5,0)-0 at level 17. Rank-2 Hermitian genera for the cheapest target: masses ≥ 10^10.8.
  Ideal-lattice genera with mass < 10^4: m = 165 (mass 842/3, 92 620 Hermitian classes, 𝔞 = (√5), 5-modular),
  220, 264, 300. Not enumerated: needs Cl(ℚ(ζ_m)) in degree 80 (bnfinit failed at degree 72, §8.31). Principal
  classes from cyclotomic units: m = 200 two lattices, killed (norm 4); m = 165, 220, 300 inconclusive.
- **MW80** (Shioda, y² = x³ + t⁴² + 1 over F_{41²}(t); results/r80_mw80_gram.json, scripts/r80lit_*.py): rank 80,
  even, det 41¹² (re-checked), min 14, the full Mordell–Weil lattice (Norton). Exact dual vector of norm 162/41
  (re-checked): min·min* ≤ 55.32; ≥ 23.9 (sketch). SL₂(41)-invariant forms are unique up to scale; the invariant
  lattices are MW80, MW80* and an even unimodular U (product ≤ 64). q = 83, 125 members of the family: γ 7.22, 6.79.
  Literature (results/lit_rank80.md): nothing in rank 80 beats γ = 8.02; four extremal unimodular lattices (64).
- **Group lattices** (results/r80g_*, gap/r80g_*.g, scripts/r80g_*.py): 2118 rational degree-80 characters on 410
  tables; L₂(79), SL₂(79) excluded by automorphism types. Rigorous bounds over all classes and forms:
  SL₂(81) 2η ≤ 64 (types 0/1 ≤ 32/36); SL₂(41) over ℚ(√41) ≤ 73.95 (best found 64.0), det 5⁴⁰ members min ≤ 18;
  SL₂(41) 2θ′₇ ≤ 64; PSL₂(41) 2θ₇ ≤ 48.8. Not done: 2.U₄(3).2², 2.L₄(3), S₄(5), 2ψ modules.

Open at rank 80: the m = 165 ideal-lattice genus (decisive for the order-165 structure of the cheapest target, but
needs a degree-80 class group); order-41 and order-11/13 structures (genera too large); level 23, k ≥ 10.

**ζ₁₆₅ class-group test (26 Dec 2026, scripts/r80_z165_bnf.py).** K⁺ = ℚ(ζ₁₆₅)⁺ (degree 40): bnfinit in 12.8 s,
class group trivial (GRH-conditional, PARI default). K = ℚ(ζ₁₆₅) (degree 80): bnfinit did not finish in 600 s.

**ζ₁₆₅ ideal lattices: complete, no witness (26 Dec 2026; scripts/r80_z165_enum2.py, results/r80_z165_enum2_*.json).**
Cl(ℚ(ζ₁₆₅)) ≅ ℤ/92620 (bnfinit, 4934 s; GRH-conditional). Every class reached by ≤ 6 primes over 331; Galois
group acts by multipliers, 1356 orbits. 592 orbits carry no form (no totally positive real generator of J J̄ 𝔇);
764 carry 4 forms each (totally positive units mod N(U_K), Q = 2) → 3056 lattices L = (J, Tr(β a₀ x ȳ)), each
checked even with det 5⁴⁰. Every one has an exact vector of norm ≤ 18 (BKZ-20/30, then BKZ-40/50 for the 815
BKZ-30 survivors): minima found 8–18. So no 5-modular min-20 lattice of the target (5; 40; 20, 20) is a rank-1
Hermitian lattice over ℚ(ζ₁₆₅) (conditional on GRH for the class group). Count check on ℚ(ζ₅₅): 20 lattices vs
h⁻ = 10 from the agent's mass formula — the enumeration is a superset (complete), the factor 2 is unexplained.
Not done: m = 220, 264, 300 ideal-lattice genera (larger), order-41/11/13 structures, level 23 with k ≥ 10.

**Rank 80 closed (26 Dec 2026), at the user's decision.** No witness. Left open: ideal-lattice genera over
ℚ(ζ₂₂₀), ℚ(ζ₂₆₄), ℚ(ζ₃₀₀); order-41/11/13 structures (genera too large); level 23 with k ≥ 10; the groups
2.U₄(3).2², 2.L₄(3), S₄(5) and the 2ψ modules.

### 8.37 Rank 64: multi-agent attack (26 Dec 2026)

Three agents: targets/automorphism types, group lattices, ideal lattices. **No witness.**

- **Targets and types** (results/r64_targets.md, aut_types64.md, r64_theta_n64_p23.json; scripts/r64_aut_types.py):
  level 23: no target for k ≤ 18 (proved), 19 targets for k ≥ 20. Over 75 targets the primes q ≥ 11 that can occur
  are 11, 13, 17. For (5; 32; 18, 18): theta gcd 16320; allowed types with q ≥ 7 are 7-(10,4)-4, 11-(6,4)-4,
  17-(4,0)-0 (mass 9.6·10³⁹). No rank-2 Hermitian genus has mass < 10⁵. Rank-1 genera: m = 85, 160, 240 (5 | m)
  and m = 136, 192, 204 (5 unramified), all non-empty.
- **Group lattices** (results/r64g_report.md, gap/r64g_*.g, scripts/r64g_*.py): 3781 rational degree-64 characters,
  844 after the type filter. Rigorous bounds on min·min*: SL₂(5)∘SL₂(17) 2⊗8 ≤ 51.89, 4⊗8 ≤ 48.3, others ≤ 29.7;
  2.A₆∘SL₂(17), L₂(17)×A₅, U₄(2) ≤ 48.3. The one det-5³² lattice of 2⊗8 has min ≤ 12 (agent's value; Gram matrix
  not stored, not re-checked). Not done: isotypic order-17 modules of L₂(16), L₂(17), SL₂(17) (up to ~11 form
  parameters); 2.M₁₂ (80 lattices computed, all ≤ 36, not a complete bound).
- **Ideal lattices: complete, no lattice of minimum 18** (scripts/r64_ideal_enum.py, r64_ideal_bnf.py;
  results/r64_ideal_z*_enum*.json). Class groups by bnfinit (GRH-conditional). All Galois orbits of classes either
  tested or shown to carry no form; each lattice checked even with det 5³²; every kill is an exact vector
  (LLL, BKZ-20/30). Largest minimum found: 16.

  | m | genus | Cl(K) | lattices (all killed) | minima |
  |---|---|---|---|---|
  | 85 | (β) | ℤ/6205 | 112 | 10–16 |
  | 160 | (β) | ℤ/10455 × ℤ/3 | 630 | 4–16 |
  | 240 | (β); patterns (1,3), (0,4) | ℤ/80 × ℤ/40 × ℤ/2 | 304; 536; 536 | 4–16 |
  | 204 | 𝔓𝔓̄ | ℤ/15440 | 522 | 10–16 |
  | 192 | 𝔓𝔓̄ | ℤ/20451 × ℤ/3 | 2132 | 4–16 |
  | 136 | 𝔓𝔓̄ | ℤ/4656 × ℤ/48 | 3594 | 8–16 |

  So the extremal (5; 32; 18, 18) lattice is not a rank-1 Hermitian lattice over any ℚ(ζ_m) with φ(m) = 64 in these
  genera. m = 85 re-run by the coordinator: identical output. Controls: m = 120 (rank 32) reproduces §8.7;
  m = 24 gives the rank-8 extremal 5-modular lattice. The factor 2 of §8.36 was a sign bug in the quotient by
  N(U_K) (each class counted twice; completeness unaffected), fixed here: m = 55 now gives h⁻ = 10 classes.

Open at rank 64: order-17 structures (genus mass ~10⁴⁰), isotypic order-17 group modules, 2.M₁₂.

### 8.38 Rank 84: multi-agent attack (26–27 Dec 2026)

Agents: targets/automorphism types, literature/constructions. The group-lattice agent was stopped by the model's
safeguards after the screen and the type filter (gap/r84g_*.g, results/r84g_*; no bounds). **No witness.**

- **Targets** (results/r84_targets.md, r84_theta_n84_p{17,19}.json; exact LP/Farkas): 1093 targets for p ≤ 19
  (3: 1, 5: 18, 7: 41, 11: 99, 13: 270, 17: 408, 19: 256). Cheapest (19; 42; 40, 40), 1.0013·√84, 30 free
  parameters; (3; 42; 16, 16) has none, kissing number 119 421 161 244 (two computations). p = 23 not run.
- **Types for (3; 42; 16, 16)** (results/aut_types84.md, scripts/r84_aut_types.py): prime orders 2, 3, 5, 7, 11, 43
  only; fixed-point-free types 3-(42,0), 7-(14,0), 43-(2,0). Over all targets, primes ≥ 11: 11, 13, 17, 43.
- **Hermitian genera:** only rank 1 is small. 3-modular ideal-lattice genera over ℚ(ζ_m), all non-empty:
  m = 147 (h⁻ = 5 874 617), 129 (37 821 539), 196 (82 708 823), 172 (792 653 572). Not enumerated (degree-84
  class group). Samples (98 lattices, results/r84_ideal_sample.json) all have a vector of norm ≤ 14. Rank 2 over
  ℤ[ζ43], ℤ[ζ49]: masses 10^26.2, 10^24.6.
- **SL₂(43), PSL₂(43):** 2χ (χ of degree 42) cannot have det 3⁴² (3-defect zero). 2(ψ+ψ̄): every invariant
  lattice is A₄₂⁽¹¹⁾ ⊗_O Λ, O = ℤ[(1+√−43)/2] (quoted facts on ψ, not re-proved). Exact short vectors
  (scripts/r84_psl43_tensor.py): level 3 norm 10 (need 16; re-run by the coordinator), level 5 norm 14 (22),
  level 7 norm 22 (24), level 19 ≤ 34 (40). Controls: PSL₂(7) gives Coxeter–Todd.
- **MW84** (y² = x³ + t⁴³ + 1 over F₂₅₇²(t); results/r84lit_mw84_q257_{gram,dual}.json): even, det 257¹⁴,
  vector of norm 16, dual vector of norm 620/257 (all re-checked): min·min* ≤ 38.60, γ = 6.35.
- **Literature** (results/lit_rank84.md): nothing known on 3-modular rank 84; best γ on file 7.367 (Chen);
  target not excluded by theta series or the mod-2L test of arXiv:2612.22402.
- **Controls:** ambiguous ideals of ℚ(ζ₁₂₉) (44 lattices, 3-modular) min ≤ 10; ℚ(ζ₁₇₂) principal ≤ 8; ℚ(ζ₁₄₇),
  ℚ(ζ₁₉₆) ≤ 4; K12 ⊗_{ℤ[ω]} M7 min 4 (the "min 8" of the skill notes not reproduced). BKZ-30 returns 14–18 on the
  ℚ(ζ₁₂₉) lattices; BKZ-50 is needed at this rank.

Open at rank 84: the rest of the group screen; full ideal-lattice genera (≥ 5.9·10⁶ classes); types with fixed
points for q = 5, 7, 11; order 43 outside PSL₂(43); char-2 and char-3 Mordell–Weil lattices; level 23.

**Rank 84 closed (27 Dec 2026), at the user's decision.** No witness. The separate snapshot
research/rank84-rank96/ (commit 606add8; its certificate index is lattice-certificates/README.md) goes further than
§8.38 on three points, each under the hypotheses of its own proof:
- order 5 is excluded for (3; 42; 16, 16) (proofs/prime-orders84.md; §8.38 had the 5-types only as "not excluded"),
  so the prime orders are 2, 3, 7, 11, 43, and an order-7 element is free or has fixed rank 12;
- the group screen left unfinished in §8.38 is covered: all 1 442 rows of results/r84g_filter84.txt are excluded
  (proofs/screen84.md), for isotypic rational modules only;
- C₄₃:C₂₁ and C₄₃:C₇ with faithful action are excluded (proofs/frobenius-groups.md, sextic43.md).
The standard-library suite verify_proofs.sh was run by the coordinator: no assertion failed (14 s). verify_all.sh
and the proofs themselves were not re-checked here.
Left open at rank 84: the order-43 search with an order-three normaliser (307 488 of 1 057 496 labels processed,
no survivor; resumable, cache stored outside the repository); the order-three dilation reduction (write-up pending);
order 7 and 11 structures in general; full ideal-lattice genera; modules that are sums of different rational
irreducibles; level-23 targets; char-2/3 Mordell–Weil lattices.

### 8.39 Non-modular lattices: scope and a first sample (26 Dec 2026)

**What dropping modularity changes.** The witness condition min(L) min(L*) >= n is scale-invariant and equals
gamma(L) gamma(L*) >= n, so max(gamma(L), gamma(L*)) >= sqrt(n): a witness of rank n is itself, or has a dual that is,
a lattice of Hermite invariant >= sqrt(n) in rank n.  For every n < 100 this exceeds the best known gamma_n, so no
lattice in the literature and no dual of one can be a witness, modular or not.  Modular lattices are the balanced
case (gamma(L) = gamma(L*)); a non-modular witness needs one of the two to be denser still.

**Sample.** `scripts/nonmod_ideal_sample.py M COUNT [BLOCK] [SEED]`: ideal lattices (J, Tr(a x conj y)) over Q(zeta_m),
a = a sum of 1-3 norms |b|^2 of random sparse b (totally positive, no determinant condition), J = O or a product of at
most two split primes.  Both G and D G^-1 are reduced (BKZ-20); the vectors found give the exact upper bound
rho >= min(L) min(L*) / n.  Results (`results/nonmod_ideal_sample.json`, 12 lattices per field):

| m | n | max rho |
|---|---|---|
| 65 | 48 | 0.330 |
| 85 | 64 | 0.292 |
| 136 | 64 | 0.194 |
| 91 | 72 | 0.244 |
| 123 | 80 | 0.262 |
| 129 | 84 | 0.196 |
| 119 | 96 | 0.297 |
| 153 | 96 | 0.325 |

All 96 lattices are excluded (rho < 1), by a wide margin: the modular ideal lattices of 8.37 reach rho = 0.8 in rank 64.
The best values come from a = a norm (plain trace form on an ideal); generic twists a are much worse (rho ~ 0.1),
because unbalanced embeddings of a skew the lattice.  This is a sample, not an enumeration.

**Not done.** A structured version: all (J, a) with a J conj(J) D_K = A for every ideal A of K+ of small norm (not only
the Galois-stable, modular ones), using the saved class groups of 8.37; `r64_ideal_enum.py` already does this for A
supported on the primes above 5 (`AEXP`).

### 8.40 Rank 96: order-17 non-split extensions closed (26 Dec 2026)

All 292 lattices of `research/rank84-rank96/lattice-lab/inputs/Ncomplete.json` (order-17 non-split extensions, rank 96,
even unimodular) are excluded: each has an explicit vector of norm <= 8, stored with its basis in `outputs/N17/N{i}.json`
(`N17lattices.run` asserts the norm exactly before saving).  Tally of the shortest vector found: norm 4: 4, norm 6: 3,
norm 8: 285.  Reduction passes needed (`N17lattices.py`, then `N17strong.py BLOCK SHARD NSHARDS [LOGGLOB]`):

| pass | lattices still at norm 10 afterwards |
|---|---|
| BKZ-32 | 268 (norms 4/8 found for 24) |
| BKZ-50 | 192 |
| BKZ-60 | 47 |
| BKZ-70 | 0 |

Every lattice that reached block 70 fell, most in about 2 minutes, a third in about 20.  So no even unimodular lattice of
rank 96 with minimum 10 lies in this family; the closure is unconditional given the completeness of `Ncomplete.json`
(taken from the snapshot, not re-derived here).  Logs: `logs/N17*.log`.

### 8.41 Rank 84: cyclotomic conductors 172 and 129 with an order-three normalizer (26 Dec 2026)

User-supplied certificate, added as `research/rank84-rank96/r84-conductors/` (README, two proofs, standard-library verifiers).
Claim: a rank-84 3-modular lattice of minimum 16 admits no automorphism of order 172 (char. poly Phi_172), resp. of order
129 (Phi_129), together with an order-three element normalising it and acting on the order-43 subgroup by zeta -> zeta^6.
Conductor 172: 4 Galois representatives cover all 43 twists, witness norms 12, 14, 14, 12.  Conductor 129: 18
representatives, witness norms {4: 1, 8: 2, 10: 1, 12: 7, 14: 7}.  Scope: only these simultaneous symmetries; conductor
172 or 129 alone is NOT excluded (relative class numbers 792 653 572 and 37 821 539 of the full fields, cf. 8.38).

Checked here:
* `bash verify_all.sh` (0.2 s) and `python3 -B verify_grams.py` (14 s, full 84-dimensional Grams: positive definite,
  even, det 3^42, 3 G^-1 integral, the witness vector integral with the stated norm): output identical to the logs.
* Independent PARI (bnfinit, GRH-conditional): the degree-28 fixed field E of the normaliser in Q(zeta_172) has h = 43,
  h(E+) = 1, so h^-(E) = 43; in Q(zeta_129), h(S) = 203 (cyclic), h(S+) = 1, so h^-(S) = 203.  Both as in the proofs.
  The full-field relative class numbers printed by `class_numbers.py` agree with agent S's values in 8.38.
* Read both reductions (Hilbert 90 normalisation, determinant ideal, unit-norm index, kernel generator, Galois orbits):
  no gap found; the 7-part shift by a Gauss sum (conductor 129) changes the lift of sigma, which the proof notes and which
  is harmless for a minimum test.  Not re-derived independently beyond the class numbers above.

### 8.42 Rank 84: mixed (non-isotypic) group actions, PSL2(8) closed (26 Dec 2026)

User-supplied, under `research/rank84-rank96/` (`r84-mixed/` added by me; `r84-psl8/` committed by the user):
* `r84-mixed/`: screen of sums of >= 2 distinct rational Galois orbits for nine tables (L3(2), L3(2).2, 2.L3(2),
  2.L3(2).2, Isoclinic(2.L3(2).2), L2(8), L2(8).3, U3(3), U3(3).2) by prime-order fixed ranks and the 42-dimensional
  Brauer split at 3; proof that every faithful action of 2.L3(2).2 (order 672) is excluded (`cover672.md`), any sum of
  irreducibles; `scope.md` on the order-43 searches (the quaternion reduction covers every faithful split C43:C3 action
  whose centraliser has no extra central element of order 3 or 4; completeness of q43graph needs a mass argument) and a
  short proof that no element of order 77 exists.  Survivor counts (characters, not lattices) after both tests:
  L3(2) 293, L3(2).2 5449, 2.L3(2) 362, 2.L3(2).2 0, Isoclinic 2790, L2(8) 11, L2(8).3 30, U3(3) 118, U3(3).2 3190.
* `r84-psl8/` (the user's commit ab5833f): the five mixed PSL2(8) characters left by further tests ((0,3,3,0,0), (0,6,2,0,0), (0,2,0,2,2),
  (2,1,1,0,2), (2,4,0,0,2) in degrees (1,7,21,8,27)) are excluded (`mixed-k0.md`, `k2.md`); all twelve PSL2(8).3
  characters restrict to three of them.
* `r84-psl8/isotypic/`: the isotypic PSL2(8) character (0,0,4,0,0) is excluded (seven Coxeter-Todd blocks, exhaustive
  glue test over 2 x 5 713 920 choices, plus an independent root-graph check).
So **PSL2(8) and PSL2(8).3 cannot act faithfully** on the target, in any representation.

Checked here: `screen.py` reproduces `results.json` byte for byte; `core-tables.log` regenerated with GAP (CTblLib 1.3.7
here vs 1.3.9 there) is identical; `cover672.py`, `mixed8/verify8.py`, `verify_all.sh` (PSL2(8) mixed), `verify.sh`
(isotypic, incl. C++ glue search and root-graph check) and the GAP scripts `table8.g`, `check_k2.g` all reproduce the
supplied logs.  The proofs were read for structure, not re-derived line by line.

### 8.43 Rank 84: non-isotypic symmetry search (26 Dec 2026)

User-supplied, added as `research/rank84-rank96/r84-nonisotypic/` (`baseline/` is a symlink to `../r84-mixed`, whose
files are byte-identical to the bundle's copy).  Results (faithful rational characters with >= 2 distinct orbits):

| Group | after r84-mixed (8.42) | after these tests |
|---|---|---|
| PSL2(7) | 293 | 92 |
| PGL2(7) | 5449 | 223 |
| U3(3) | 118 | 48 |
| U3(3).2 | 3190 | 231 |
| SL2(7) | 362 | 0 (all faithful actions excluded) |
| Isoclinic(2.L3(2).2) | 2790 | 0 |

The last SL2(7) character reduces to 16 rank-24 models: 10 have vectors of norm 6, the other 6 fail all 126 compatible
gluings.  With a commuting element of order 11, an elementary abelian 3-subgroup of rank 3 is impossible; rank 2 leaves
one character pattern.  Survivors satisfy only necessary conditions; no lattice was constructed.

Checked here: `bash verify.sh python3 gap` (GAP 4 with CTblLib 1.3.7 and PrimGrp; 53 s) regenerates the GAP tables and
reproduces every candidate list and log, both in the scratch copy and in the repository copy.  `central-covers/positive.md`
read for structure.

### 8.44 Rank 84: C11 x C3^2 excluded (26 Dec 2026)

User-supplied, added as `research/rank84-rank96/r84-nonisotypic/commuting-primes/c11-c3-square/`.  The single pattern
left by the commuting-primes screen (8.43) is impossible: a rank-40 summand M with M' = 3M* gives either M' = M (min 16
at the denominator-three cusp contradicts the forced coefficient identity g_3 - 120 g_0 = -12040/27) or a 3-modular
rank-40 lattice C with min >= 6 that would need >= 108 240 vectors of norm 6, while its level-3 theta series allows
<= 60 060.  Hence **no faithful action of C11 x C3^2**.  Checked here: `python3 -B verify_c11e2.py` reproduces
`verification.log` (exact rational arithmetic).  The modular-forms argument was read for structure, not re-derived.

### 8.45 Plan: building lattices for the remaining PSL2(7) characters (26 Dec 2026)

**Why PSL2(7) is the hub.** All 48 U3(3) and all 231 U3(3).2 candidates of 8.43 restrict (GAP class fusions) to PSL2(7)
characters in the list of 92 (`r84-nonisotypic/psl2-7/candidates.json`); the 223 PGL2(7) candidates restrict to 35 of the
92 or to the isotypic 12 chi_7.  So closing the 92 mixed characters plus 12 chi_7 closes all four groups.  (12 chi_7 for
the bare group L3(2) is not a row of the isotypic screen `screen84.csv`; it is treated here as candidate 93.)

**Notation.** S = PSL2(7), P = C7, B = N_S(P) = 7:3 = P<y>, w an involution inverting the torus (S = B u BwB).  Character
(t, a, b, d, k) on (1, 3+3bar, 6, 7, 8); known: t + d + 2k = 12, k = a + b - t, b >= t, k != 1; L (x) Z_7 is projective,
hence isomorphic to P_1^t + P_3^a + P_5^(b-t) + P_7^d (PIMs 1+6, 3+3bar+8, 6+8, 7): the 7-adic module is determined.
F = L^P = sqrt(7) K with K Coxeter-Todd, pi_F(L) = F/7.  There are 29 distinct triples (t, d, k) among the 92.

**Key reduction (compressed operator).**  Put Bop = 7 pi_F w |_F, an endomorphism of K.  Then
* Bop is integral on K, self-adjoint, and Bop y = y^-1 Bop;
* on K (x) Q it has eigenvalue 7 on the chi_1 part (rank t), -1 on the chi_7 part (rank d), and Bop^2 = 7 on the chi_8 part
  (rank 2k, the y-moving part).  (Hecke algebra e_P QS e_P: traces of e w e are 1, -1/7, 0 and of (e w e)^2 are 1, 1/49,
  2/7 on chi_1, chi_7, chi_8; computed from the class of w u_b, to be re-verified in GAP.)
* The Gram matrix of Lambda_P = ZS.F (rank t + 7d + 8k, the part of L in the principal 3-block 1, 7, 8) is determined by
  (K, y, Bop): diagonal blocks 7 G_K, off-diagonal blocks G_K y^i Bop y^j.  Lambda_P is a sublattice of L, so any vector of
  norm < 16 in it excludes the datum (this is the mechanism of the PSL2(8) exclusions "three translates of a root").
On N = K^y (rank t + d): Bop = 8E - 1 with E the projection on the chi_1 part, i.e. N contains N_1 + N_7 (orthogonal) with
glue of exponent dividing 8 = [S:B], N_1 = L^S rescaled; on R (y-moving, rank 2k) Bop is a self-adjoint similarity of
norm 7 intertwining y and y^-1.  This is a finite problem on the Coxeter-Todd lattice.

**Stage 0 (hours).** GAP: verify the Hecke eigenvalues above and the analogous ones for the two classes of S4 (fixed rank
t + b, eigenvalue -1/6 on chi_6, glue exponent | 7) and for A4, D8, S3; export class representatives y of order 1 or 3
in Aut(CT) with fixed rank 12 - 2k (data: `psl2-7/ct.g`, 46 trace triples already tabulated).
**Stage 1 (gate; 1-2 days).** For each of the 29 triples and (0, 12, 0): enumerate all (y, Bop) up to the centraliser of
y in Aut(CT).  Method: backtracking on the images of a reduced basis of N and of R under C = Bop - 3 (C^2 = 16 on N) resp.
Bop (Bop^2 = 7 on R), pruned by C^T G C = 16 G, G C symmetric, and orbit reduction for the first image; then integrality
on K.  Fallback if the search is too wide: enumerate N_1 through its genus (rank t <= 6, level | 24, minimum >= 4).
Output: `results/r84_psl27_stage1.json` (per triple: number of data, or "no operator": the triple is excluded).
**Stage 2 (same code path).** Build Lambda_P for every datum, check evenness, run LLL/BKZ; a vector of norm < 16 kills the
datum.  Record survivors with Gram matrices.  Decision point: report counts; if no datum survives for a triple, all its
characters (and those of PGL2(7), U3(3), U3(3).2 above it) are excluded.
**Stage 3 (chi_6 part; days).** For surviving data, L^S is known.  Enumerate Q = L^(S4) for both classes: rank t + b,
Q contains L^S + Q_6 with glue of exponent | 7, Q_6 of rank b - (t-part) with minimum >= 16 and determinant bounded by the
7-adic glue 7^(t + 5(b-t)) and the 2-glue; rank <= 6 lattices near the Hermite bound form a short list.  Lambda_6 = ZS.Q
(Gram from Q and the eigenvalue -1/6).  Kill by short vectors.
**Stage 4 (chi_3 + chi_3bar part, a > 0).** L meets V_3^a in a Hermitian Z[(1+sqrt(-7))/2]-lattice locally of the form
(Klein lattice) (x) H, H of rank a <= 6; enumerate H with the induced minimum and determinant bounds.  21 of the 92
characters have a = 0 and skip this stage: do those first.
**Stage 5 (assembly).** Lambda_0 = Lambda_P + Lambda_6 + Lambda_3 has finite {2, 3, 7}-index in L.  Enumerate S-invariant
overlattices in Lambda_0^# (MeatAxe on the p-parts; at 7 the answer is forced by projectivity), keep the even 3-modular
ones, BKZ.  A lattice that survives BKZ-70 is a genuine candidate for the target and gets reported at once; proving
minimum 16 would be a separate job.

**Expectation.** Stage 1-2 is cheap and decides most triples: either no integral operator exists or Lambda_P is short.
The method is the user's own (compressed operators), applied uniformly.  It is primarily an exclusion engine; a positive
outcome needs a datum to survive all five stages.

### 8.46 U3(3): 26 of 48 excluded; theory-first reduction for PSL2(7) (26 Dec 2026)

**U3(3) bundle** (user-supplied, `research/rank84-rank96/r84-nonisotypic/u3-3/lattice-tests/`): involution eigenlattices
with a quaternion subgroup, an order-8 gluing bound and theta constraints exclude 26 of the 48 mixed U3(3) characters;
22 remain (`remaining.json`).  Checked here: `bash verify.sh <r84-nonisotypic> python3` reproduces every log and JSON
(81 s); the GAP check reproduces `gap.log` when GAP autoloads its packages (with `-A` this installation stops for want
of SmallGrp).  The 22 survivors restrict to 18 PSL2(7) characters over 13 of the 29 triples (t, d, k):
(0,2,5), (0,4,4), (0,6,3), (1,3,4), (1,5,3), (2,0,5), (2,2,4), (2,4,3), (2,6,2), (3,1,4), (4,0,4), (4,2,3), (4,4,2).

**Decision (user): theoretical reduction before long computations.**  Stages 3-5 of 8.45 are on hold.  Established so far:
1. *Operator lemma* (8.45).  The spectrum of T = 7 pi_F w|_F on K (x) Q was confirmed numerically in the permutation
   representation on S/P: eigenvalues 7, -1, +-sqrt(7), +-sqrt(7).  Since S = B u BwB, the operators for all double
   cosets are y^i T; each is self-adjoint with the same spectrum and T + yT + y^2 T = 0 on the y-moving part.
2. *Translate bound.*  For x in K outside the chi_1 part, g_1 x - g_2 x is a nonzero vector of L of norm
   2 (7|x|^2 - (x, y^i T x)), so the integral form q(x) = 7|x|^2 - (x, Tx) on K / N_1 (rank 12 - t, positive definite) has
   minimum >= 8.  On the y-fixed part this says: the projection of K^y to the chi_7 part has minimum >= 1.
3. *The family k = 0* (characters (t, 0, t, 12-t, 0), t = 1..6).  Here y = 1 on K and T = 8E - 1: the datum is a primitive
   sublattice N_1 of rank t of Coxeter-Todd whose glue with its orthogonal complement is a 2-group of exponent <= 8.
   For t = 1 this is a primitive vector v with (v, K) = Z or 3Z: norm 4 or 8 in K, or norm 12 or 24 in 3K^#; four
   configurations, and for norm 4 the translate bound holds (projection minimum 3).
4. *chi_8 part.*  On the y-moving lattice R (rank 2k), y and T generate an order in the quaternion algebra (-3, 7)_Q,
   which is split (Hilbert symbols trivial at 2, 3, 7, infinity).  So there is no parity obstruction on k, and
   R (x) Q = (plane) (x) W with W of dimension k.
5. *Local structure.*  7-adic: determined (projective).  3-adic: 3, 3bar, 6 have defect zero; the principal block
   {1, 7, 8} has cyclic defect and Brauer tree 1 - 8 - 7, hence finitely many indecomposable lattices.  All remaining
   freedom is 2-adic (principal 2-block {1, 3, 3bar, 6, 7}, defect group D8) and in the global genus.
No whole triple has been excluded by pure thought yet.

**Next theoretical steps (each needs at most minutes of computation):**
A. Classify the Z_2 S-lattices in the rational irreducibles (chi_7: A_7, D_7, E_7 and duals occur; chi_6; 3 + 3bar) and set
   up the multiplicity-lattice calculus L cap V_chi^m = sum_i X_i (x) H_i; derive the resulting Hermite-type inequalities
   (minimum <= min(X_i) min(H_i), determinant accounting against the glue bound of `results/r84g2_glue.md`).
B. Decide by hand or by a search on Coxeter-Todd (rank 12, minutes) for which triples an operator T exists at all.
C. The S4 analogue for chi_6 (two classes; eigenvalue -1/6 on chi_6, glue exponent | 7).
D. Only then compute: priority to the 13 triples under the surviving U3(3) characters.

### 8.47 PSL2(7): local lattice classification and its inequalities (26 Dec 2026)

Details: `results/r84_psl27_local.md`; code `scripts/r84_psl27_local.py`, `scripts/r84_psl27_gluetest.py`.
* Classified all Z_p S-lattices in the rational irreducibles (graduated orders, checked by machine): 10 lattices in chi_7
  (only p = 2 matters), 4 in chi_6 (p = 2, 7), 4 in chi_8 (p = 3, 7), one Hermitian lattice in chi_3.  The orders for
  chi_6 and chi_8 are hereditary, so the local type of an isotypic component is one integer per prime; the only real
  2-adic freedom is in the chi_7 component.
* Derived min(M) <= gamma_m Gamma_V det(M)^(1/nm) with Gamma = 4.333, 3.397, 5.115 for chi_7, chi_6, chi_8.  It beats
  Blichfeldt only at large multiplicity and excludes no character.
* Lemma G (glue bounds) run on the 92 + 1 characters excludes exactly one, chi_1 + chi_6 + 11 chi_7, by a 1.6 per cent
  margin.  91 + 1 remain.
* Verdict: determinant/Hermite arguments are exhausted for PSL2(7).  The remaining theoretical leverage is exact
  structure: step B (which operators T exist on Coxeter-Todd) and involution eigenlattices with theta constraints as in
  the U3(3) tests.

**Group-lattice agent (finished).**  Files `results/r84g2_*`, `scripts/r84g2_*`, `gap/r84g2_*`; summary in
`results/r84g2_summary.md`.  Claimed new result: if 43 divides |G| then L (x) Q is isotypic (proof uses CFSG and Glauberman;
not yet reviewed line by line here).  Its character screens are weaker than r84-nonisotypic on the shared tables;
impossible element orders 64, 77, 176, 189, 224, 297, 392, 441.

### 8.48 U3(3).2: 231 -> at most 36 by restriction (26 Dec 2026)

User-supplied bundle `research/rank84-rank96/r84-nonisotypic/u3-3/extension/`.  Restricting the 231 U3(3).2 characters to
U3(3) and using the 26 lattice-level exclusions of 8.46 removes 195.  Left: 31 with mixed restriction (over 11 base
characters) and 5 restricting to 6 copies of the degree-14 irreducible (outside the mixed test).  A mod-3 radical
factor screen trims the choices on the 31 rows from 581 to 269 but removes no row.  Checked here: `tables.g`
regenerates `tables.log` (GAP with autoloaded packages), `verify.py` reproduces `verification.log` and
`restriction-results.json` byte for byte.  These are character candidates, not lattices.  If this branch is reopened,
the mod-3 factors on the 31 rows are the first thing to examine (user's suggestion).

### 8.49 U3(3).2: mod-3 factors on the 31 rows (26 Dec 2026)

`research/rank84-rank96/r84-nonisotypic/u3-3/extension-cyclic/` (README there).  Three further necessary tests on the
269 radical vectors of the 31 mixed rows: (1) level-12 theta test for the outer involution 2b, (2) determinant and
gluing test for the cyclotomic parts of the 2-elements 2a, 4a, 4b, 8a, 2b, 4c, 8b, (3) Frobenius-Schur parity (all
indicators are +).  **Nothing is excluded: 269 -> 269, 31 rows remain** (plus the 5 isotypic-over-base rows).  Closest
miss: a rank-16 part that would need Hermite invariant 3.039.  Conclusion: character-and-factor conditions are
exhausted for U3(3).2 as well; further progress needs lattices (or theta series of the rank 16-20 parts, level 48).

### 8.50 Theta / Hermite on the rank-16 parts: U3(3).2 row 228 excluded (26 Dec 2026)

The closest misses of 8.49 needed a rank-16 lattice of minimum 4 and determinant 81 (Hermite 3.039).  The
Cohn-Elkies bound (arXiv math/0110009, Table 3, checked against the PDF) gives gamma_16 <= 3.0264, so these parts are
impossible.  Rerunning the cyclic test with exact/Cohn-Elkies/Blichfeldt constants: **U3(3).2 row 228 is excluded**,
269 -> 253 radical vectors, **30 mixed rows remain** (+ 5 isotypic-over-base).  Independent theta check for the even case:
every even 3-elementary rank-16 lattice of determinant 3^4 has N1 = 48 + 9 M1 >= 48 roots (`theta_even16.py`); the odd
case with oddity 0 dies by a shadow argument; only odd with oddity 4 rests on Cohn-Elkies alone.  All remaining rows
keep >= 4 bits of slack in every cyclic part, so further theta work on these parts is not expected to pay.  The PSL2(7)
glue test rerun with Cohn-Elkies constants: unchanged (1 exclusion).  Details: `r84-nonisotypic/u3-3/extension-cyclic/README.md`.

### 8.51 Cohn-Elkies constants in the U3(3) tests (26 Dec 2026)

`research/rank84-rank96/r84-nonisotypic/u3-3/hermite-rerun/` reruns the user's U3(3) lattice tests with exact gamma_24 and
Cohn-Elkies constants (rigorous) and, as a sensitivity test only, with the numerical LP values in ranks 40-48.  In both
modes the 22 U3(3) survivors are unchanged (one rank-30 theta list loses a value).  The binding conditions are theta and
gluing, not Hermite.  Correction to `archive/CAMPAIGN_BRIEF.md`: the LP values for gamma_44 and gamma_48 quoted there as
"certified" come from numerical data whose positivity was not verified by its authors; do not use them for exclusions.
Status of U3(3)/U3(3).2 after 8.46-8.51: U3(3) 22 characters, U3(3).2 30 mixed rows (253 radical vectors) + 5 isotypic.

### 8.52 PSL2(7) step B: the compressed operator on Coxeter-Todd; five k = 3 triples excluded (26 Dec 2026)

`research/rank84-rank96/r84-nonisotypic/psl2-7-operator/` (README there).  Question: for which (t, d, k) does K =
Coxeter-Todd carry T integral, self-adjoint, T y = y^-1 T (y of order 3 in Aut K, trace 12 - 3k), T = 8E - 1 on
N = K^y (E of rank t), T^2 = 7 on R = K cap ker(1+y+y^2), and q(x) = 7|x|^2 - (x,Tx) >= 8 off the 7-eigenspace?
Complete enumeration per class of y (7 classes of order 3 in Aut K, all real, checked in GAP): T_N from X = T_N - 3
with X^2 = 16 by row backtracking; T_R from its image S = T(R), a Lagrangian 7R < S < R split along pi = 3 + omega
(116 / 3652 / 285 704 choices for k = 3 / 4 / 5; for k = 5, t in {0,2} via C(y)-orbits, 394 orbits); glue matched on
K/(N+R) (3-elementary); q computed on K.
**Result:** k = 3 kills (0,6,3), (1,5,3), (5,1,3), (6,0,3) (no integral T at all) and (4,2,3) (integral T exist,
none with q >= 8).  Every k = 4, 5, 6 triple and (2,4,3), (3,3,3) has an operator with q >= 8; so do the even-t
k = 0 triples and (0,8,2), (2,6,2), (4,4,2) (built from Aut(K) involutions c inverting y: T = c(3+y) + 1+y+y^2).
Follow-up (27 Dec): the remaining six triples all carry operators with q >= 8.  k = 2, t = 1, 3, 5, 6: search seeded by a
short vector of the small eigenlattice (norm bounds 72 / 22 / 26 / 32 from the 2-group glue and q >= 8), up to C(y),
with rank pruning (`open_k2.py`, `glue_cache.py`).  k = 0, t = 3, 5: N_1 spanned by 3 or 5 orthogonal minimal vectors,
for which 8E = sum 2(., v_i) v_i is integral (`k0_frames.py`).  **Step B is complete: exactly the five k = 3 triples
are excluded.**
Checks: a direct T_R search gives the same 6048 operators for k = 3; an independent mod-3 hash of C^-1 D C gives
integral glued operators only for t = 2, 3, 4; for t = 4 every gluing T_N has an explicit n with 0 < q(n) <= 6.
A 4-design moment test (minimal and norm-6 shells of K) excludes nothing.
**Effect:** PSL2(7) characters 92 -> 78 (14 removed).  U3(3): 22 -> 16 (rows 1, 11, 13, 15, 20, 21 of
`u3-3/lattice-tests/remaining.json`; fusion-independent).  U3(3).2: 30 mixed rows -> 26 (rows 21, 24, 28, 30).
Side result: order-43 traversal round 1 finished (1 223 314 classes, 657 flagged, smallest shell 11 pairs, no
survivor); round 2 finished with no new classes (still 1 223 314, 657 flagged); round 3 started.

### 8.53 PSL2(7): involution theta test with an order-4 element; 78 -> 53 (27 Dec 2026)

`research/rank84-rank96/r84-nonisotypic/psl2-7-involution/` (README there).  The U3(3) bundle's involution test,
adapted: A, B = eigenlattices of z; det B = 2^s 3^e with e read off the mod-3 radical choices of the PSL2(7) screen,
det A = 2^s 3^(42-e), both must pass the level-12 theta test with the same s (previously only the ranks were used).
u in C(z) = D8 of order 4 with u^2 = z acts freely on B: theta coefficients divisible by 4, vanishing half-coset shells
below norm 8, e even; and B* free over Z_2[i] gives s <= min(m,u+) + min(m,u-), m = rank B / 2.
**Result:** PSL2(7) 78 -> 53 (22 by exponent matching alone, 3 more by the order-4 action).  The order-4 bound applied
to U3(3) directly (class of size 378) removes remaining rows 0 and 2: **U3(3) 16 -> 14**; U3(3).2 mixed rows 22, 25, 29,
31, 32 lie over row 2: **U3(3).2 26 -> 21 mixed rows** (+5 isotypic).  Checks: the copied routine with order 8
reproduces the bundle's quaternion lists; no U3(3) survivor restricts to a character the control run excludes; no
exclusion depends on the rank-36 rule; Hermite input is Blichfeldt (rigorous).
**PGL2(7): 223 -> 184** (`pgl27_theta.py`): 35 by restriction (30 step B, 5 involution test), 4 by the inner involution
with x of order 8, x^4 = z (free C8 action on B, 3-exponent = 0 mod 4, order-8 glue bound); outer involution: none.
Klein-four splitting of B (B > B^b + uB^b, the three mixed V-eigenlattices isometric under S4; exact 3-adic split,
elementary 2-adic glue, Blichfeldt on X and W): **nothing excluded**, all 188 passing (e, s) pairs feasible, slack about
12 bits in the 2-exponent of X (would need the descent glue rank g <= 7, unbounded).  Determinant arguments on the
involution pieces are exhausted; what remains is construction or theta series for non-modular genera.

### 8.54 PSL2(7) stage 2: principal-block lattices Lambda_P = Z S . F (27 Dec 2026)

`research/rank84-rank96/r84-nonisotypic/psl2-7-build/` (README there).  Gram of the 24 translates of F = sqrt(7) K from a
datum (y, T): blocks 7 G Y^i (h in P y^i P) and (Y^-i)^T G T (h in P y^i w P).  On the 50 Aut(K)-involution data for the
surviving triples: Gram PSD, even, rank exactly t + 7d + 8k in every case.  LLL kills most (vectors of norm 8, 12);
**9 data in 8 triples have exact minimum >= 16** (qfminim): (2,10,0) min 28 rank 72, (4,8,0) min 24, (6,6,0) min 24,
(0,8,2) rank 72, (2,6,2), (0,4,4) x2, (2,2,4), (0,0,6) min 16.  Samples only, so no triple is excluded.  Next: example
operators for the other 9 triples (complete C(y) lists for exclusions), then stages 3/4 (chi_6 and chi_3 parts, glue,
3-modularity).

### 8.55 PSL2(7) stages 3/4: theory-first plan (27 Dec 2026)

Planning round; full text in `research/rank84-rank96/r84-nonisotypic/psl2-7-build/PLAN_stage34.md`.  Claims to verify first:
a datum (y, T) fixes the whole character (a = (t + 5k - v_7(det Lambda_P))/2); a dual test on sqrt3 (Lambda_P* cap
Lambda_P/3); for t = 0 or d = 0 with a in {0, k} the Aut(K)-involution pairs (both orders of T) are complete.  If
these hold: (0,6,0,0,6), (0,0,6,0,6), (0,5,0,2,5), (2,5,2,0,5) excluded (53 -> 49).  Then: complete datum lists per
character, principal-block kills, 2-adic completion of L_17, Q-side genera (W, H), assembly.
**Stage 0 done** (`psl2-7-build/invariants.py`, 252 data = 63 Aut pairs x {y, y^-1} x {two orders of T}): rank, v_7 =
t+5k-2a (a read off T(R)), v_3 = 6+6j, {2,3,7}-smooth determinants all confirmed; dual test proved and applied; completeness
for a in {0,k}, t = 0 or d = 0 re-derived.  **Excluded: (0,6,0,0,6), (0,0,6,0,6), (0,5,0,2,5), (2,5,2,0,5): PSL2(7)
53 -> 49; PGL2(7) 184 -> 171**; U3(3), U3(3).2 unchanged.  Complete datum lists with survivors: (0,2,0,8,2), (0,0,2,8,2)
(datum 50), (0,4,0,4,4), (0,0,4,4,4) (data 29, 53).
**Stage 1, k = 3 and 4 done** (`psl2-7-operator/stage1.py`; complete lists up to C(y), both k = 4 classes): every datum
of 12 characters dies at stage 2 (primal or dual vector of norm <= 14): all six of the triples (2,4,3), (3,3,3) and
(4,2,6,0,4), (3,1,6,1,4), (3,3,4,1,4), (2,3,3,2,4), (2,4,2,2,4), (1,3,2,3,4).  **PSL2(7) 49 -> 37; PGL2(7) 171 -> 124;
U3(3) 14 -> 10 (rows 3, 5, 9, 18); U3(3).2 21 -> 13 mixed rows** (55, 58, 60, 61, 99, 103, 105, 106).  Eight k = 4
characters survive with explicit data (e.g. (0,2,2,4,4): 25 orbits).  Next: k = 5, 6, 2, 0.
**Stage 1, continued.**
- k = 5 complete (`stage1_k5b.py`, reduced by the stabilisers of the Lagrangian representatives). 7 more characters
  excluded; only (0,2,3,2,5) and (1,2,4,1,5) survive.
- k = 2, t = 6: all 5 orbits die, so (6,2,6,2,2) is excluded.
- k = 6, class 1: 106 subspace orbits (a = 6 − dim A). (0,3,3,0,6) and (0,2,4,0,6) survive.
- **PSL2(7) 37 -> 29; PGL2(7) 124 -> 106; U3(3) 10 -> 8; U3(3).2: 8 cyclic rows left (223-230).**
- Running: k = 2 for t = 1-5 (complete seed bounds for t = 2, 4 added to open_k2.py), and k = 6 class 7.
- k = 0 still needs an enumeration design (the Fable planning call hit its usage limit).
