# Rank-84 exclusions for PSL₂(8) and PSL₂(8).3

The target is a positive definite integral 3-modular lattice of rank
84 and minimum squared length 16. All six rational characters remaining from
the \(PSL_2(8)\) screen are excluded. The twelve characters remaining
from the \(PSL_2(8).3\) screen restrict to three of the excluded base
characters. This rules out either group as a subgroup of the target's
isometry group.

## Base group

Coordinates count the rational Galois orbit sums of degrees
\((1,7,21,8,27)\). This is the same order used in the previous screen.

| Multiplicities | Obstruction |
|---|---|
| \((0,0,4,0,0)\) | Every candidate three-block gluing gives a vector of squared length 12 or 14 |
| \((0,3,3,0,0)\) | An integral orthogonal splitting at two would give two odd-rank factors in an even fixed block unimodular at two |
| \((0,6,2,0,0)\) | The group permits at most 18 norm-four pairs in a rank-six sublattice. The exact enumeration requires at least 19 |
| \((0,2,0,2,2)\) | Three translates of a root give a vector of norm 12 in the full lattice |
| \((2,1,1,0,2)\) | An integral compressed operator would have an eigenvalue of negative 3-adic valuation after squaring and dividing by three |
| \((2,4,0,0,2)\) | Three translates of a root give a vector of norm 12 in the full lattice |

[Proof for the two cases with no degree-27 component](mixed-k0.md) · [Proof for the three remaining cases](k2.md)

[Isotypic proof](isotypic/proof.md) · [Independent root-graph proof](isotypic/root-graph.md) · [Preliminary character and fixed-space tests](mixed8.md)

## Extension

Four of the twelve characters restrict to \((0,2,0,2,2)\), two to
\((2,1,1,0,2)\), and six to \((2,4,0,0,2)\). The verifier checks their
restrictions against all class fusions in the supplied table extraction.
Restriction preserves the lattice, its form and its minimum.

## Reproduction

Run both checks from this directory with Python 3 and assertions enabled.

```bash
bash verify_all.sh
bash isotypic/verify.sh
```

The first command checks the mixed cases and extension using the standard
library. The second requires NumPy, cypari2 and a C++17 compiler named
`g++`. It accepts a Python interpreter path as its first argument.

GAP with CTblLib can regenerate the character data by running
`table8.g`. The script `check_k2.g` independently checks the small
degree-seven and degree-nine tables used in the compressed operators.
The fixed-space arguments use the previous rank-84 parity and
prime-order certificates.
[Mixed and extension verification](verification.log) · [Isotypic verification](isotypic/verification.log) · [Earlier rank-84 certificates](../lattice-certificates/README.md)
