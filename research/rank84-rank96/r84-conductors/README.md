# Rank-84 cyclotomic lattices with an order-three normalizer

The target is an even positive definite 3-modular lattice of rank 84
and minimum squared length 16. The calculations concern a cyclotomic
action of conductor 172 or 129 and an order-three normalizer acting
faithfully on its order-43 subgroup.

| Conductor | Representatives tested | Squared norms of exclusion witnesses |
|---:|---:|---|
| 172 | 4 Galois representatives covering 43 twists after identifying the two determinant-prime choices | 12, 14, 14, 12 |
| 129 | 18 representatives | 4 once, 8 twice, 10 once, 12 seven times, 14 seven times |

Every representative contains a vector of squared length below 16.
The tests use explicit vectors and make no estimate of the exact
minimum. Cyclotomic actions without the specified normalizer lie
outside the calculation.

- The conductor-172 reduction uses the degree-28 relative class
  group and the Galois action on its 43 twists. [Conductor 172 proof](conductor172/conductor172.md)
- The conductor-129 reduction uses norm-one ideals, ramified-prime
  shifts and the order-seven Galois action on the 29-part of the class
  group. [Conductor 129 proof](conductor129/notes129.md)
- The trace models meet the rank, determinant, parity and
  3-modularity conditions. [Modularity argument](modularity.md)

Run the standalone verification in the search order with Python 3.10
or later and assertions enabled.

```bash
bash verify_all.sh
```

The verifiers require only the Python standard library. The code used
to construct the Gram matrices and find the vectors is included
separately and uses the existing e-type helpers and cypari2.
[Verification output](verification.log)

Set PYTHONPATH to the e-type checkout and run `python3 -B verify_grams.py`
to reproduce the optional check in the full 84-dimensional Gram matrices.
[Gram verification output](Gram-verification.log)
