# Symmetry and gluing certificates for the two lattice targets

The goals are positive definite 3-modular rank 84 of minimum 16 and unimodular rank 96 of minimum 10. The parity arguments in ranks 84 and 96 force evenness. All norms are squared lengths. **Neither target has been constructed here.** Each exclusion below needs its stated extra symmetry or construction hypothesis. The combined results do not prove nonexistence.

| Rank | Extra assumption excluded or restricted | Argument |
|---|---|---|
| 84 | All 1,442 rows of the supplied character list, including all 807 entries originally passing the level-3 screen | proofs/screen84.md and inputs/screen84.csv |
| 84 | Odd lattices excluded. Involutions other than −I have smaller eigenspace dimension 36 or 38–42. Order-three fixed rank is zero or 22–48 | proofs/two84.md and proofs/three84.md |
| 84 | An elementary abelian group of order eight with all seven traces −12 and a nontrivial normalizing order-three action | proofs/cyclic-blocks84.md |
| 84 | No order 5. Possible prime orders restricted to 2, 3, 7, 11, 43. No order-seven element fixes a minimal vector | proofs/prime-orders84.md |
| 84 | C₇ × C₇ commuting with an order-three isometry or a 3-modular isometry | proofs/seven-squared84.md |
| 84 | Sylow 7-subgroup larger than 49, and a quaternion normalizer of an 11-cycle acting centrally by −I | proofs/fixed-spaces.md |
| 84 | The rational representation from the specified degree-42 pair of 3.G2(3)M2 | proofs/u3.md |
| 84 | C₄₃:C₂₁ and the smaller C₄₃:C₇ with faithful action | proofs/frobenius-groups.md and proofs/sextic43.md |
| 96 | Odd lattices excluded. Possible prime orders restricted to 2, 3, 5, 7, 13, 17. Both 13 and 17 must act without fixed vectors. The Sylow 7-subgroup has order at most 7 | proofs/prime-orders96.md |
| 96 | Every involution other than −I has a 48-dimensional fixed space. The centralizer of an element of order 17 has only the involution −I | proofs/two96.md |
| 96 | Split C₁₇:C₈ with faithful action, all 35,728 refinements closed | proofs/real17.md |
| 96 | Full split normalizers C₁₃:C₁₂, C₁₇:C₁₆, C₁₉:C₁₈ with faithful action | proofs/thirteen.md, proofs/frobenius-groups.md and proofs/odd-multiplicity.md |
| 96 | PSL₂(17) and all faithful actions of SL₂(17) | proofs/psl17.md, proofs/sl17.md, proofs/sl17-all.md and proofs/quaternion-mass.md |
| 96 | Split C₁₃:C₆, 704 sample flags on eleven models excluded. No full-family claim | proofs/real13.md |
| 96 | Two symmetry families of binary graph gluings of the supplied 48-dimensional lattice, including 979,200 maps for the weaker commuting conditions | proofs/glue48.md |

## Reproduction

Use Python 3.10 or later with assertions enabled. For the extended checks install NumPy and cypari2 and have a C++17 compiler named g++ available. The calculations were run with NumPy and PARI/GP via cypari2 on Linux. From the extracted directory run

    bash verify_all.sh

The smaller suite with only Python's standard library is

    bash verify_proofs.sh

The larger suite checks the small-dimensional reductions and explicit witnesses. It does not run a heuristic short-vector search in either high dimension. The group-theoretic arguments, mass formula, Hermite bounds and classifications used in the reductions are given in the accompanying notes. The orbit computations compile polar13.cpp, ctconjugates.cpp and roots17.cpp in a temporary directory. The bundled projection scripts provide the representation models. The ordinary and Brauer table data for the rank-84 audit can be regenerated with GAP as described in proofs/screen84.md. The additional module data for the faithful SL₂(17) representation can be regenerated with Python and GAP using

    gap -q -b sl17-characters.g
    python3 sl17_testmod.py
    gap -q -b inputs/sl17_gens.g sl17_modules.g

This last calculation is separate from verify_all.sh. The PSL₂(17) algebra checks use verify_image.py and run in the larger suite.

The scripts under proofs/ are the initial standard-library checks. Other verify*.py programs in the top-level directory inspect the remaining certificates. A vector below the requested minimum suffices to disqualify that construction, regardless of whether it is shortest.
