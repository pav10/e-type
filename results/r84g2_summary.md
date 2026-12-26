# r84g2: group lattices at rank 84, the non-isotypic case (agent T2, 26 Dec 2026)

Target: even 3-modular lattice L of rank 84, minimum 16.  Labels: **[proved]**, **[tool]** (a necessary
condition implemented in code, rigorous up to the stated float margin), **[partial]** (run incomplete).

## 1. New: order 43 forces an isotypic module  [proved]

results/r84g2_order43.md, Theorem A: if 43 divides |G| for a finite group G acting faithfully on L,
then L ⊗ ℚ is isotypic.  Steps: (1) every element commuting with an order-43 element σ is ±I, or makes
V a ℚ(ζ129)- or ℚ(ζ172)-line (an involution with 42/42 eigenspaces is killed by a rank-42 Blichfeldt
bound, using that 3 is inert in ℚ(ζ43)); (2) V|N_G(⟨σ⟩) is isotypic; (3) a mixed V is V₁ ⊕ V₂ with
dim V_i = 42; (4) Glauberman's correspondence gives O_{43'} ⊆ {±I} on each V_i, hence G acts faithfully
on both; (5) F*(G) = L2(43) or SL2(43) times {±I}, index ≤ 2 (uses CFSG through Lemma S); (6) the
characters of L2(43), SL2(43) (GAP) leave only V₁ ≅ V₂.
Reproduce: `python3 scripts/r84g2_order43_check.py`; `gap -q gap/r84g2_order43.g`
(output results/r84g2_order43_gap.txt).
Consequence: every group action involving order 43 is covered by the isotypic theory (screen84.md and
the order-43 certificates); the only open order-43 cases are isotypic ones (e.g. the quaternion
C43:C3 search, whose module 2W is isotypic).  Corollary 1 there (C_G(⟨σ⟩) = ⟨σ⟩ × {±I} when V is
reducible) is the centralizer statement quoted in r84-mixed/scope.md.

## 2. Glue lemma  [proved; tool]

results/r84g2_glue.md, Lemma G: for a G-invariant U (sum of isotypic components) the glue
A = L/(L_U ⊥ L_{U⊥}) has |A| ≥ (16/γ_d)^d 3^{−⌊d/2⌋} (d = dim U or 84 − dim U), while |A| is at most
∏ p^{e_p c_p} with e_p from the central idempotents and c_p the common p-modular composition length.
Applied also to every cyclic subgroup ⟨y⟩ (only cyclotomic multiplicities needed).
Implemented in gap/r84g2_screen.g (GlueTest, CycGlue) and scripts/r84g2_cyclic_types.py.

**Overlap.** The orthogonal-splitting special case (no common composition factor ⇒ integral splitting)
is the argument used in r84-nonisotypic/psl2-7/README.md ("Fixed-point-free order seven is impossible")
and in r84-psl8; Lemma G is the quantitative version.  On the tables already treated, my screen is
WEAKER than r84-nonisotypic: e.g. L2(7) 539 → 408 characters (mine; non-faithful images and unproved
Schur indices included) versus 92 there; U3(3) 196 → 171 versus 48.  No new exclusion is claimed for
L3(2), L3(2).2, 2.L3(2), U3(3), U3(3).2, L2(8).

## 3. Element orders  [proved, elementary]

`nice python3 -u scripts/r84g2_cyclic_types.py 1` (about 25 min; log results/r84g2_cyclic_types.log,
data results/r84g2_cyclic_types.json): for each order n = 2^a3^b7^c11^e (2^a ≤ 128, 3^b ≤ 81, 7^c ≤ 49)
it searches cyclotomic multiplicity vectors of one isometry subject to the prime-order fixed ranks and
the cyclic glue test (60 s limit per order).  Minimal impossible orders: **64, 77, 176, 189, 224, 297,
392, 441** (all multiples follow).  Checked by hand for 64, 176, 189, 224, 297 that the prime-order fixed ranks alone suffice (e.g. 189:
the order-7 power fixes U_27, dim ≥ 18; 297: the order-11 power fixes U_27; 176: the order-11 power must
fix exactly 4 dims); 77 is the r84-mixed/scope.md observation.  Undecided within the time limit: 216, 264,
288, 324, 336, 396, 432, 504, 588, 648, 792, 864, 1008, 1296, 2592.  Every other order has an admissible
type (example in the log).  Whether the glue test is ever needed for an order was not checked separately.

## 4. Library-wide screen  [partial]

gap/r84g2_screen.g runs over all non-solvable CTblLib tables with π(G) ⊆ {2,3,7,11} (43 removed by §1)
and all rational characters of degree 84 with ≥ 2 distinct constituents, testing fixed ranks, 7-part,
Brauer split at 3, cyclic glue and Lemma G.  It was stopped after 5 tables
(results/r84g2_screen_raw.txt; e.g. (2^(1+8).2^3)a.L3(2): 436 → 310 characters, budget-limited): the
survivor counts for groups with many small constituents are in the thousands, i.e. the character-level
tests do not decide such groups.  Not a classification; not continued.

## 5. Remark: exclusion by subgroups

A faithful G restricts faithfully to every subgroup.  Hence G is excluded as soon as it contains a
subgroup already excluded in all actions: PSL2(8) (r84-psl8), SL2(7) = 2.L3(2) and
Isoclinic(2.L3(2).2), 2.L3(2).2 (r84-nonisotypic, r84-mixed), C11 × C3² (commuting-primes), an element of
order 5, 13, …, 64, 77, 176, 189, or (mixed case) of order 43.  E.g. every group with a subgroup
SL2(7) (such as 2^{1+…}.L3(2) extensions containing it), any extension containing L2(8) (e.g.
(7×L2(8)).3).  This was not systematically applied to the library (needs subgroup data).

## Open
Mixed actions of groups with π(G) ⊆ {2,3,7,11} and nonabelian sections L3(2) or U3(3) beyond the
r84-nonisotypic survivors; all solvable groups; isotypic order-43 cases (quaternion search).
No surviving lattice was constructed; no Gram matrix produced.
