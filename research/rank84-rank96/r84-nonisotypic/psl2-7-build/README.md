# PSL₂(7) construction, stage 2: the principal-block lattice Λ_P = ℤS·F

This is stage 2 of the plan in PLAN §8.45. Stage 1 is step B in `../psl2-7-operator/`.

**What Λ_P is.** Write F = L^P = √7·K, with K the Coxeter–Todd lattice. A datum (y, T) on K, with T = 7π_F w|_F,
determines the Gram matrix of the 24 translates gF (one for each coset gP). For h = g⁻¹g′ the block is:

* 7·G·Yⁱ if h ∈ P yⁱ P;
* (Y⁻ⁱ)ᵀ G T if h ∈ P yⁱ w P.

These are well defined because Y T Y = T. The translates span Λ_P ⊂ L, of rank t + 7d + 8k. That is the part of L
in the principal 3-block {χ₁, χ₇, χ₈}. Any vector of norm < 16 in Λ_P kills the datum.

**Code.** `lambda_p.py` builds the Gram matrix, using S acting on P¹(𝔽₇), and extracts a basis with `qflllgram`.
`run_aut.py` runs it on the Aut(K)-involution data of step B (`aut_pairs.json`, T = c(3+y) + 1 + y + y²) for the
triples of the 53 surviving characters (`result_aut.json`). `deep.py` counts the vectors of norm ≤ 14 exactly with
`qfminim` and finds the exact minimum (`result_deep.json`, about 10 s per datum).

**Consistency.** For all 50 data, the 288 × 288 Gram matrix is positive semidefinite, even, and of rank exactly
t + 7d + 8k.

## Results (Aut(K)-involution data only; these are samples, not complete enumerations)

| triple (t,d,k) | rank Λ_P | data | killed by LLL (norm 8 or 12) | exact min ≥ 16 |
|---|---:|---:|---:|---|
| (2,10,0) | 72 | 1 | 0 | datum 7: min 28 (6006 vectors at most 28) |
| (4,8,0) | 60 | 1 | 0 | datum 9: min 24 |
| (6,6,0) | 48 | 6 | 5 | datum 5: min 24 |
| (0,8,2) | 72 | 1 | 0 | datum 50: min 16 (126 vectors) |
| (2,6,2) | 60 | 1 | 0 | datum 48: min 16 (126) |
| (4,4,2) | 48 | 8 | 8 | none |
| (6,2,2) | 36 | 1 | 1 | none |
| (3,3,3) | 48 | 4 | 4 | none |
| (0,4,4) | 60 | 2 | 0 | data 29, 53: min 16 (2016, 252) |
| (2,2,4) | 48 | 16 | 14 (datum 25 by exact count: 504 vectors of norm ≤ 14) | datum 22: min 16 (2016) |
| (4,0,4) | 36 | 2 | 2 | none |
| (1,1,5) | 48 | 6 | 6 | none |
| (0,0,6) | 48 | 9 | 8 | datum 12: min 16 (11 340) |

So 9 data in 8 triples give principal-block lattices with minimum ≥ 16. These are the first explicit partial
lattices for the PSL₂(7) characters. A killed datum does not exclude its triple, because the data here are only
samples.

## Next

1. Data for the other 9 surviving triples: (3,9,0), (1,7,2), (3,5,2), (5,3,2), (2,4,3), (1,3,4), (3,1,4), (0,2,5),
   (2,0,5). This needs the step-B searches to store example operators. Complete lists up to C(y) would allow
   exclusions by stage 2.
2. Stage 3/4: add the χ₆ part (S₄ fixed lattice) and the χ₃ + χ̄₃ part (Hermitian ℤ[(1+√−7)/2]-lattice) to a surviving
   Λ_P, glue, and test 3-modularity and minimum 16.

## Reproduction

```bash
python3 run_aut.py     # result_aut.json (about 2 min)
python3 deep.py 22     # one datum; result in deep_22.json (gathered into result_deep.json)
```
