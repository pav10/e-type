# Rank-84 tests for mixed PSL₂(8) actions

The target is a positive definite integral 3-modular lattice of rank
84 and minimum squared length 16. All five mixed rational characters
remaining from the \(PSL_2(8)\) screen are excluded. All twelve
\(PSL_2(8).3\) characters from the corresponding screen restrict to
three of these five, so they are excluded as well.

## Base group

Coordinates count the rational Galois orbit sums of degrees
\((1,7,21,8,27)\). This is the same order used in the previous screen.

| Multiplicities | Obstruction |
|---|---|
| \((0,3,3,0,0)\) | An integral orthogonal splitting at two would give two odd-rank factors in an even unimodular fixed block |
| \((0,6,2,0,0)\) | The group permits at most 18 norm-four pairs in a rank-six sublattice. The exact enumeration requires at least 19 |
| \((0,2,0,2,2)\) | Three translates of a root give a vector of norm 12 in the full lattice |
| \((2,1,1,0,2)\) | An integral compressed operator would have an eigenvalue of negative 3-adic valuation after squaring and dividing by three |
| \((2,4,0,0,2)\) | Three translates of a root give a vector of norm 12 in the full lattice |

[Proof for the two cases with no degree-27 component](mixed-k0.md) · [Proof for the three remaining cases](k2.md)

The \(PSL_2(8)\) character \((0,0,4,0,0)\) is isotypic and outside these
five exclusions. [Preliminary character and fixed-space tests](mixed8.md)

## Extension

Four of the twelve characters restrict to \((0,2,0,2,2)\), two to
\((2,1,1,0,2)\), and six to \((2,4,0,0,2)\). The verifier checks their
restrictions against all class fusions in the supplied table extraction.
Restriction preserves the lattice, its form and its minimum.

## Reproduction

Run the following in this directory with Python 3 and assertions
enabled. The checks use the Python standard library. The base group
checks run before the extension check.

```bash
bash verify_all.sh
```

GAP with CTblLib can regenerate the character data by running
`table8.g`. The script `check_k2.g` independently checks the small
degree-seven and degree-nine tables used in the compressed operators.
The fixed-space arguments use the previous rank-84 parity and
prime-order certificates.
[Verification log](verification.log) · [Earlier rank-84 certificates](https://github.com/pav10/e-type/tree/606add8c23bb12fb3d305a0dd06bc071052ac277/research/rank84-rank96/lattice-certificates)
