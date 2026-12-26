# Rank-84 non-isotypic symmetry search

The target is a positive definite integral 3-modular lattice of rank 84
and minimum squared length 16. The search focuses on groups that survived
the earlier mixed-character screen and on small groups with a central
element of order eleven. Counts are for faithful rational characters
using at least two distinct constituent orbits for the named group.

| Group | Earlier mixed candidates | After the new tests |
|---|---:|---:|
| PSL₂(7) | 293 | 92 |
| PGL₂(7) | 5,449 | 223 |
| U₃(3) | 118 | 22 |
| U₃(3).2 | 3,190 | 231 |
| SL₂(7) | 362 | 0 |
| Isoclinic(2.L3(2).2) | 2,790 | 0 |

- The surviving PSL₂(7) and PGL₂(7) characters are listed as multiplicities
  with GAP row labels. [Proof and results](psl2-7/README.md) · [Candidate rows](psl2-7/candidates.json)
- The U₃(3) and U₃(3).2 lists also record the allowed characteristic-three
  composition vectors. The final compression test removes one row
  from each group. [Proof and results](u3-3/mixed-u3.md) · [Compression test](u3-3/supplement/compression.md) · [Character-screen candidates](u3-3/final-candidates.json)
  The lattice-level follow-up excludes 26 of the 48 mixed base characters.
  [Lattice proofs and verifiers](u3-3/lattice-tests/README.md) · [22 remaining base characters](u3-3/lattice-tests/remaining.json)
- The two central-cover exclusions are complete. The last SL₂(7)
  character yields 16 rank-24 models. Ten have norm-six witnesses
  immediately, and the other six each fail all 126 compatible
  gluings. The other order-672 cover was excluded by the earlier
  mod-three argument. [Local reductions](central-covers/cover.md) · [Last case](central-covers/positive.md) · [Earlier cover](reference/earlier-cover672.md)
- With a commuting order-eleven element, an elementary abelian
  3-subgroup of rank two or larger is impossible. The final rank-two
  pattern fails an exact theta-series test. [Character screen](commuting-primes/README.md) · [Final exclusion](commuting-primes/c11-c3-square/c11e2.md)

The survivors satisfy the specified necessary conditions. The checks
found no rank-84 lattice with the requested minimum.

## Run the verifiers

Use Python with assertions enabled, NumPy and cypari2. Run from this
directory.

```bash
bash verify.sh
```

The first optional argument selects a Python interpreter. A second
optional argument selects GAP to regenerate the tabulated group
calculations. GAP 4.14 with CTblLib and PrimGrp was used. The supplied
inputs fix the exact character-table row orders, so the ordinary
verification can be run without GAP. [Earlier geometric certificate index](https://github.com/pav10/e-type/blob/ab5833fa7e781c224b31e4af79f894036843729c/research/rank84-rank96/lattice-certificates/README.md)
