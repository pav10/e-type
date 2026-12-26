# Verification package for e-type

The calculations used pav10/e-type at ee1adb9bc3d59dcf6aaff7b31be6b25619168a8a with Python 3.12, cypari2 2.2.4 (PARI 2.17.2), cysignals 1.12.6, fpylll 0.6.4 and NumPy 2.5.5. All results use squared norms. [Definitions and scope](notes.md)

## Results

All 114 samples are excluded by explicit vectors. This does not prove nonexistence outside the tested families.

| Rank | Base samples | Twisted samples | Largest squared norm among saved witnesses | Required minimum |
|---:|---:|---:|---:|---:|
| 84 | 22 | 22 | 14 | 16 |
| 96 | 54 | 16 | 8 | 10 |

Four rank-96 cases initially gave 10. One was at conductor 420 and three were twists at conductor 195. The stronger check found a norm-8 vector in each. The file verification.txt gives counts by conductor and witness norm. The six matrices already in the repository are checked separately.

## Check the evidence

The standalone verifier needs only cypari2. It reads the JSON files next to it and verifies the matrix identities and witnesses without running any searches. Run the following from the repository root with the project dependencies installed.

```sh
python3 research/rank84-rank96/etype-checks/verify.py
python3 research/rank84-rank96/etype-checks/targets.py
python3 research/rank84-rank96/etype-checks/external_checks.py
```

The second script compares the repository's extremal theta coefficients to the beginning of an independent 100-term calculation from divisor sums for A₂ and E₈. The third checks the six existing pairs of matrices and vectors in external/. Their witness norms are 14 at rank 84 and 8 at rank 96.

## Reproduce the samples

These commands generate new JSON files alongside the generator. Run them on a fresh copy of the scripts to preserve the supplied results. Positive conductor arguments select the base family. Negative arguments select twists. The second pass revisits the cases whose initial witnesses did not exclude them. Witnesses may differ across platforms.

```sh
export OPENBLAS_NUM_THREADS=1
out=$(mktemp -d)
cp research/rank84-rank96/etype-checks/*.py "$out/"
python3 "$out/cyclotomic.py" 129 147 195 208 224 260 280 288 312 336 360 420
python3 "$out/cyclotomic.py" -129 -147 -195 -208 -224 -260 -280 -288
python3 "$out/recheck.py" cases-420 twisted-195
python3 "$out/verify.py"
```

A successful run of verify.py confirms upper bounds and lattice properties only. It gives no lower bound beyond those implied by positive definiteness and evenness.
