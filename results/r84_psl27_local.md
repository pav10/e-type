# PSL2(7): local lattices in the rational irreducibles and the block-weighted Hermite bound

S = PSL2(7), |S| = 168.  Rational irreducibles: chi_1, chi_3 + chi_3bar, chi_6, chi_7, chi_8.
Reproduce: `python3 scripts/r84_psl27_local.py` (20 s, needs GAP) and `python3 scripts/r84_psl27_gluetest.py`.

## 1. Classification

For V absolutely irreducible over Q and p a prime at which the p-modular constituents of V are pairwise different, the
image of Z_p S in End(V) is a graduated order: with E_i the constituent pieces of a reference lattice X0, the Z_p S-lattices
in V are exactly X_h = sum_i p^(h_i) E_i with h_i - h_j <= m_ij.  The script enumerates the lattices by repeated maximal
sublattices (GAP MeatAxe) and checks that the list equals the integer points of that polytope.

| V | p | constituents | exponent matrix m | lattices up to scaling |
|---|---|---|---|---|
| chi_7 | 2 | 1, 3, 3' | [[0,0,0],[3,0,1],[3,1,0]] | 10 |
| chi_7 | 3, 7 | irreducible | | 1 |
| chi_6 | 2 | 3, 3' | [[0,1],[0,0]] (hereditary) | 2 |
| chi_6 | 7 | 1, 5 | [[0,0],[1,0]] (hereditary) | 2 |
| chi_6 | 3 | irreducible | | 1 |
| chi_8 | 3 | 1, 7 | [[0,0],[1,0]] (hereditary) | 2 |
| chi_8 | 7 | 3, 5 | [[0,1],[0,0]] (hereditary) | 2 |
| chi_8 | 2 | irreducible | | 1 |
| chi_3 (over Z[(1+sqrt(-7))/2]) | all | irreducible at every prime | | 1 (class number 1) |

So up to scaling there are 10 ZS-lattices in chi_7, 4 in chi_6, 4 in chi_8 and one Hermitian lattice in chi_3.
Minimum and determinant of each (reference forms: A_7, A_6, and the rank-8 lattice of flags):

| V | local types (p: h) | min | det | gamma |
|---|---|---|---|---|
| chi7 | ((0, 1, 1),) | 8 | 32768 | 1.8114 |
| chi7 | ((0, 2, 2),) | 24 | 134217728 | 1.6561 |
| chi7 | ((0, 0, 1),) | 4 | 512 | 1.6407 |
| chi7 | ((0, 1, 0),) | 4 | 512 | 1.6407 |
| chi7 | ((0, 0, 0),) | 2 | 8 | 1.4860 |
| chi7 | ((0, 2, 3),) | 32 | 8589934592 | 1.2190 |
| chi7 | ((0, 3, 2),) | 32 | 8589934592 | 1.2190 |
| chi7 | ((0, 3, 3),) | 56 | 549755813888 | 1.1777 |
| chi7 | ((0, 1, 2),) | 8 | 2097152 | 1.0000 |
| chi7 | ((0, 2, 1),) | 8 | 2097152 | 1.0000 |
| chi6 | ((0, 0), (0, 0)) | 2 | 7 | 1.4460 |
| chi6 | ((1, 0), (0, 0)) | 4 | 448 | 1.4460 |
| chi6 | ((0, 0), (0, 1)) | 42 | 1977326743 | 1.1855 |
| chi6 | ((1, 0), (0, 1)) | 84 | 126548911552 | 1.1855 |
| chi8 | ((0, 0), (1, 0)) | 28 | 5931980229 | 1.6808 |
| chi8 | ((0, 1), (0, 0)) | 42 | 241162079949 | 1.5866 |
| chi8 | ((0, 0), (0, 0)) | 6 | 50421 | 1.5500 |
| chi8 | ((0, 1), (1, 0)) | 168 | 28372477543919901 | 1.4747 |

The chi_7 list contains E_7 (type (0,1,1)), A_7 and its relatives; the best Hermite invariants are 1.811, 1.446, 1.681.

Consequences for an isotypic component M = L cap V^m (V (x) W, W = Q^m):
* locally M_p = (+)_i E_i (x) H_i with Z_p-lattices H_i in W satisfying p^(m_ij) H_j <= H_i; S-invariant forms are phi0 (x) psi;
* for chi_6 and chi_8 the orders are hereditary: M_p is a direct sum of copies of the two lattices, so its local
  isomorphism type is one integer u_p (0 <= u_p <= m) per prime; at 7 this integer is fixed by projectivity of L (x) Z_7;
* for chi_3 + chi_3bar, M = X0 (x)_O H for a Hermitian O-lattice H of rank a: no local freedom at all;
* the only component with real 2-adic freedom is chi_7 (3 constituents, 10 lattices, non-hereditary).

## 2. The inequality

Let P_j = (+)_i p^(m_ij) E_i (the projective lattices).  For a tuple J = (j_p) let X_J be the global lattice with
local types P_(j_p) and H_J the global lattice with local components H_(j_p).  Then X_J (x) H_J <= M, more generally
X_h (x) p^(e_j(h)) H_j <= M with e_j(h) = max_i (m_ij - h_i).  With weights w_J = prod_p n_(j_p)/n one has
sum_J w_J log det H_J = (log det M - m log det phi0)/n, hence

    min(M) <= gamma_m * Gamma_V * det(M)^(1/(nm)),
    Gamma_V = prod_J rho_J^(w_J) / det(phi0)^(1/n),   rho_J = min_h min(X_h) prod_p p^(2 e_(j_p)(h)).

Computed: **Gamma = 4.333 (chi_7), 3.397 (chi_6), 5.115 (chi_8)**.  (For chi_3 + chi_3bar the analogue is 2 gamma_(2a) if the
Hermitian lattice is the Barnes lattice P_6 with minimum 4 and determinant 7^3; that identification is from the
literature and was not recomputed, so it is not used below.)

## 3. How strong is it

Gamma_V is much larger than the Hermite invariant of the best single lattice, because the inclusion that is always
available uses the projective lattices, which are poor.  Against the plain bound gamma_(nm) (Blichfeldt) the new bound is
better only for large multiplicity:

| V | m | Gamma_V * gamma_m (lower est.) | Hermite gamma_{nm} (upper bd) | new bound wins? |
|---|---|---|---|---|
| chi7 | 1 | 4.333 | 1.811 | no |
| chi7 | 2 | 5.003 | 2.896 | no |
| chi7 | 3 | 5.459 | 3.791 | no |
| chi7 | 4 | 6.128 | 4.670 | no |
| chi7 | 5 | 6.567 | 5.540 | no |
| chi7 | 6 | 7.216 | 6.402 | no |
| chi7 | 7 | 7.849 | 7.259 | no |
| chi7 | 8 | 8.666 | 8.112 | no |
| chi7 | 9 | 8.666 | 8.962 | yes |
| chi7 | 10 | 8.919 | 9.809 | yes |
| chi7 | 11 | 9.983 | 10.654 | yes |
| chi7 | 12 | 10.006 | 11.497 | yes |
| chi6 | 1 | 3.397 | 1.665 | no |
| chi6 | 2 | 3.922 | 2.636 | no |
| chi6 | 3 | 4.280 | 3.410 | no |
| chi6 | 4 | 4.804 | 4.169 | no |
| chi6 | 5 | 5.149 | 4.920 | no |
| chi6 | 6 | 5.657 | 5.663 | yes |
| chi6 | 7 | 6.153 | 6.402 | yes |
| chi6 | 8 | 6.794 | 7.137 | yes |
| chi6 | 9 | 6.794 | 7.868 | yes |
| chi6 | 10 | 6.992 | 8.598 | yes |
| chi6 | 11 | 7.826 | 9.325 | yes |
| chi6 | 12 | 7.844 | 10.050 | yes |
| chi8 | 1 | 5.115 | 2.000 | no |
| chi8 | 2 | 5.907 | 3.154 | no |
| chi8 | 3 | 6.445 | 4.169 | no |
| chi8 | 4 | 7.234 | 5.168 | no |
| chi8 | 5 | 7.753 | 6.156 | no |
| chi8 | 6 | 8.519 | 7.137 | no |
| chi8 | 7 | 9.266 | 8.112 | no |
| chi8 | 8 | 10.230 | 9.083 | no |
| chi8 | 9 | 10.230 | 10.050 | no |
| chi8 | 10 | 10.529 | 11.015 | yes |
| 3+3bar | 1 | 2.309 | 1.665 | no |
| 3+3bar | 2 | 2.828 | 2.636 | no |
| 3+3bar | 3 | 3.331 | 3.410 | yes |
| 3+3bar | 4 | 4.000 | 4.169 | yes |
| 3+3bar | 5 | 4.117 | 4.920 | yes |
| 3+3bar | 6 | 4.619 | 5.663 | yes |

(left column: Gamma_V times a lower estimate of gamma_m; a sharper linear-programming bound for gamma_(nm) would
remove most of the "yes" rows.)

## 4. Effect on the 92 + 1 characters

`scripts/r84_psl27_gluetest.py` applies Lemma G of `results/r84g2_glue.md` to every isotypic component of every
character, with gamma replaced by the smaller of the two bounds.

* The block-weighted bound excludes **no** character.
* Lemma G alone (not previously run on the 92) excludes **one**: (t, a, b, d, k) = (1, 0, 1, 11, 0), i.e.
  chi_1 + chi_6 + 11 chi_7.  Exact arithmetic for the chi_6 component (rank 6): the glue has exponent dividing 28, its
  2-part has at most 2 layers of order <= 2^6 and its 7-part order <= 7, so |A| <= 28672, while Lemma G(i) needs
  |A| >= 16^6 * 3 / 64 / 27 = 29127.1.  The margin is 1.6 per cent, and the argument rests on gamma_6^6 = 64/3.

Conclusion: the classification is complete and gives a clean description of the local freedom, but Hermite-type
inequalities built on it do not reduce the list.  91 PSL2(7) characters (and 12 chi_7) remain.
