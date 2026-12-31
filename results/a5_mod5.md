# A5b: mod-5 obstructions (31 Dec 2026)

All of these use only the 5-adic structure that every target lattice has:
- L is extremal 5-modular, with det 5^32 and 5L^# ⊂ L ⊂ L^#;
- the quotients Q = L/5L^# and D = L^#/L are 32-dimensional F_5 G-modules;
- each carries a nondegenerate symmetric invariant form, b mod 5 and 5b mod 5 respectively;
- together their composition factors are those of χ mod 5.

No lattice computation is involved.

## Theorem Q (orthogonal submodule)

Over F̄_5 (p odd), a module M with a nondegenerate symmetric G-form has composition factors U + U* + (orthogonal-type simples), where U is maximal isotropic. Proof: U^⊥/U has no isotropic submodule, so it is semisimple, and each simple summand inherits a symmetric form.

So in the Brauer characters of both Q and D:
- every simple of symplectic type (Brauer indicator −1) occurs with even multiplicity;
- every non-self-dual simple occurs as often as its dual;
- the Brauer character is invariant under the Frobenius x ↦ x⁵, because Q and D are defined over F_5.

Q must take 32 dimensions out of χ mod 5 and leave 32 for D. Code: `gap/a5_mod5.g` (`QTest`, and `QAll` for subgroups and central products).

## Theorem Q+ (type)

- **Q is forced to plus type.** On the genus member 8×(A4 ⊕ 5A4^{-1}), Q has discriminant 1, so it is of plus type (pari check in the commit log). This is a genus invariant.
- **Type from a fixed-point-free element.** Let g be 5-regular with neither 1 nor −1 as an eigenvalue on M. Then type(M) is the product of (−1)^{mult} over the ⟨5⟩-orbits of eigenvalues that are closed under inversion. Such an orbit is an F_{5^d}-norm form, which is of minus type; every other orbit is hyperbolic.
- **Result.** Implemented as `QTestPlus`. It kills nothing beyond Theorem Q on the current survivors.

## Clifford–Frobenius (`gap/a5_clifford5.g`)

**Setting.** H = 2^{1+6}_-.U4(2) (or 3×H), and its faithful 32s, which have character field ℚ(√−3).
- By Clifford theory, 32 = ψ̃ ⊗ θ, where ψ is the faithful 8 of O_2(H) and θ is a faithful 4 of 2.U4(2).
- θ is irreducible mod 5 (checked against the decomposition matrix). Hence 32 mod 5 is irreducible.
- 5 is inert in ℚ(√−3), so the Frobenius sends the Brauer character of 32 to that of its conjugate, and the two differ on 5-regular classes.

**Conclusion.** No Frobenius-stable 32-dimensional Q exists.
- This kills every character whose restriction to H consists of faithful 32s.
- That covers the faithful 64 of 2^{1+6}_-.U4(2).2 and of (3×2^{1+6}_-.U4(2)).2, which restrict as 32 + 32̄. It needs no 5-modular table of the group.

## Symplectic single modules (`gap/a5_symp5.g`)

**Setting.** χ = 2ρ with ρ of indicator −1, and ρ mod 5 = φ irreducible.

**Argument.**
- Q = φ.
- φ admits only alternating invariant forms: reduce the unique invariant lattice M, which satisfies M^# = 5^k M.
- But Q carries a symmetric form. Contradiction.

**Applied to 2.(A6×A6).2².**
- Its 32s of indicator −1 are irreducibles no. 22 and 23.
- Restricted to N = 2.A6∘2.A6 they give 2σ, where σ is a 16 that is irreducible mod 5 and G-stable.
- So ρ = σ̃ ⊗ τ, with τ the 2-dimensional projective irreducible of 2² with nontrivial cocycle. This stays irreducible mod 5.

## Effect

| set | before | killed here | left |
|---|---|---|---|
| the 136 without 1-dim constituents, after A5a | 104 | 15 | **89** |

The 15 kills on the 104:
- 2.M12, 2.M12.2 and Isoclinic(2.M12.2): 3, by direct Q;
- 2^{4+6}:(A5×3):2: 4, by Q on 2^{4+6}:(A5×3);
- the 2^{1+6}_-.U4(2) family: 6, by Clifford–Frobenius;
- 2.(A6×A6).2² (2×32, indicator −1): 2, by the symplectic argument.

On all 2 698 A4 survivors, direct Q kills 23. The subgroup sweep was still running when this was written.

## What is left (89)

- **(3×U4(2)):2 (48), (D10×2.(A5×A5).2).2 (30), 3^4.A6.D8 (2) and 2^{1+6}_-.2^4.A5 32+16+10+3² (4).** These are multi-component.
  - The obstruction is the 2- and 3-adic glue exponent between components, bounded by central elements (c = 9–5400).
  - The next tool is the lattice-graph bound. With L 2- and 3-adically unimodular, L^# ∩ V_S equals L_S away from 5 and L_S^# at 5. So min L · min L^# ≤ min(L_S) · min(L_S + 5-part of L_S^#) for an invariant lattice L_S, and these come from a finite explicit list.
- **Single modules (5):**
  - 2.(A6×A6).2²: 2×32 with ρ of indicator +1 and Schur index 2 (2 characters), and 32+32 (1);
  - 2^{1+6}_-.2^4.A5 2×32 (1);
  - 2×2.M12 10+10̄+10+10̄+12+12 (1).
  - Each of these is consistent with Theorems Q and Q+. The tensor-symplectic structure forces plus type, so no contradiction is available from forms.
