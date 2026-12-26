# Rank-84 mixed-character checks

The target is an even positive definite integral 3-modular lattice of
rank 84 and minimum squared length 16. The earlier 1,442-row audit is
about specified isotypic rational characters. This calculation permits
sums of distinct rational Galois orbits in nine selected character tables.

## Exact exclusion and more restricted possibilities

- Every faithful action of the group named `2.L3(2).2` in CTblLib is
  excluded. The proof uses the two orthogonal 42-dimensional mod-3
  factors and the rank-36 involution constraint. [Proof](cover672.md)
- Further geometric tests for \(PSL_2(8)\) leave six possible characters,
  five of them mixed. For \(PSL_2(8).3\) they leave twelve, all mixed.
  [Proof and arithmetic](mixed8/mixed8.md)
- The quaternion reduction includes every faithful split \(C_{43}:C_3\)
  action. The committed round-one progress is a partial traversal.
  [Scope and recorded snapshot](scope.md)

## A screen of nine tables

Each row below counts faithful rank-84 sums with at least two distinct
Galois orbits. The first count imposes the prime-order fixed ranks.
The second also checks the 42-dimensional Brauer-character split at
three. The checker imposes Frobenius stability, duality and even
multiplicities of alternating simples on both halves. It also checks
the fixed ranks of the two halves where the fixed-lattice determinant
forces an equal split. These additional rank tests use orders seven
and eleven and involutions of eigenspace ranks 36 and 48.

| GAP table | After prime tests | After Brauer tests |
|---|---:|---:|
| L3(2) | 293 | 293 |
| L3(2).2 | 6,572 | 5,449 |
| 2.L3(2) | 402 | 362 |
| 2.L3(2).2 | 758 | 0 |
| Isoclinic(2.L3(2).2) | 3,181 | 2,790 |
| L2(8) | 12 | 11 |
| L2(8).3 | 32 | 30 |
| U3(3) | 153 | 118 |
| U3(3).2 | 3,739 | 3,190 |

The separate \(PSL_2(8)\) results above use further tests and count
isotypic characters along with the mixed ones. The counts in this
table concern characters. A survivor still needs a realizable rational
module, a stable integral lattice and a verified minimum.

## Reproduction

From this directory use Python 3 with assertions enabled.

```bash
python3 -B screen.py core-tables.log reproduced.json
cmp results.json reproduced.json
python3 -B cover672.py
cd mixed8
python3 -B verify8.py
```

The input `core-tables.log` can be regenerated with
`gap -A -T -q -x 4096 export.g`, using GAP 4.14 and CTblLib 1.3.9.
