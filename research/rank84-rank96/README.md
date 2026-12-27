# Rank 84 and rank 96 lattice searches

This snapshot records the searches stopped on 2026-12-26 at 06:05 UTC. The targets
are rank 84, 3-modular, with minimum 16, and rank 96, unimodular, with minimum 10.
Minima are squared lengths. The existence of both targets remains unresolved.
Each exclusion applies under the hypotheses in its proof.

- Verified exclusions, certificate data and independent verifiers. [Certificate index](lattice-certificates/README.md)
- Search scripts, proof drafts, explicit vectors, input data, partial results and logs. [Lab records](lattice-lab/)
- Initial cyclotomic samples, checks of the target theta series and the six external witnesses. [Initial checks](etype-checks/README.md)
- Early experiments and the BKZ strategies used in the saved environment. [Scratch records](scratch/)
- Order-43 traversal records, progress and stabilizer results. [Checkpoint metadata](quaternion43/)

The initial calculations used repository commit `ee1adb9bc3d59dcf6aaff7b31be6b25619168a8a`.
The character-table audit also used data from `23388cf5157c3fd6ff62b2f8d157fd6468ed4c0f`.

## Check the certificates

From the repository root, use Python with assertions enabled. The full suite
needs NumPy, cypari2 and a C++17 compiler named `g++`. The saved environment used
Python 3.12, cypari2 2.2.4, cysignals 1.12.6, fpylll 0.6.4, NumPy 2.5.5,
GAP 4.14.0 and CTblLib 1.3.9. The original full run passed. [Verification log](lattice-lab/logs/new-full-suite.log)

```bash
bash research/rank84-rank96/lattice-certificates/verify_all.sh
```

For the standard-library checks, run `verify_proofs.sh` in the same directory.
The certificate suite checks explicit witnesses and the stated finite
reductions. The lab also contains exploratory scripts with separate
dependencies. Compile the C++ sources with `g++ -std=c++17 -O3` where a lab
script calls a local executable. The archived `rungap` launcher uses the original
Cloud installation paths. Use your GAP installation for those scripts.

## Rank 84

- The non-isotypic search excludes faithful actions of `SL₂(7)`, its order-672 extensions, and `C₁₁ × C₃²`. It also records the remaining characters for four other groups. [Proofs, candidates, and verifiers](r84-nonisotypic/README.md)
- A follow-up excludes faithful actions of `PSL₂(8)` and `PSL₂(8).3` on the target. [Proofs and verifiers](r84-psl8/README.md)
- The character-table audit covers the supplied 1,442 rows. A smaller projection replaced the large PARI kernel calculation for `SL₂(43)`. [Audit](lattice-certificates/proofs/screen84.md) · [Projection](lattice-certificates/sl43.py)
- The separate order-three dilation check on seven Coxeter–Todd blocks checked 343 moment triples in one case. Of 958,707 representatives in the other case, 1,756 passed the local tests and 1,734 failed the normalizer condition. The remaining 22 had norm-12 witnesses. The full account of the reduction is pending. The order-four experiment left eight entries without a witness and its modularity filter is unfinished. [Dilation log](lattice-lab/logs/verify_dilation7.log) · [Order-four log](lattice-lab/logs/B4process.log)
- The order-43 search with an order-three normalizer finished rounds 0, 1 and 2 (round 0: 1,223,104 classes; round 1: 1,223,314 classes, 210 new; round 2: no new classes). It flagged 657 for stabilizer checks, recorded a smallest shell of 11 pairs and exported zero survivors. Round 3 (the next prime) is running. [Progress](quaternion43/progress.json) · [Search log](lattice-lab/logs/q43main.log)

## Rank 96

- The certificates exclude the `SL₂(17)` family and 704 sampled flags for the split order-13 construction. [Order 17](lattice-certificates/proofs/sl17-all.md) · [Order 13](lattice-certificates/proofs/real13.md)
- The non-split order-17 checks recorded 70 principal auxiliary classes of mass 8903/1134 and 292 secondary classes of mass 3991/30. The pilot extension run recorded eight vectors of norm 4 or 8. A full check of the extensions and a standalone verification of the base tensor witnesses are pending. [Principal check](lattice-lab/logs/verify_base17.log) · [Secondary check](lattice-lab/logs/verify_NS17.log) · [Pilot run](lattice-lab/logs/N17.log)
- The `SL₂(13)` traversal saved 14 classes and stopped during work on a further signature. [Saved classes](lattice-lab/inputs/Q13all.json) · [Cursor](lattice-lab/outputs/Q13walk.json)

## Resume a saved search

The order-43 matrix cache was saved separately as `lattice-cache43.bin.zst`
(1,218,267,366 bytes). Its SHA-256 is
`facb619427e6a856f01783c5fda4ce6838f1551cc4b600fe5f860b3f0288873c`.
Restore it from the separately saved archive. The vertex file in Git stores 25
bytes per record. The cache can include writes from the interrupted batch.
The cursor in `progress.json` determines where to resume.

```bash
zstd -d /path/to/lattice-cache43.bin.zst -o research/rank84-rank96/quaternion43/lattices.bin
```

From the repository root with the project dependencies installed, run the
desired command. Both searches update their saved state as they run.

```bash
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH="$PWD:$PWD/scripts"
cd research/rank84-rank96/lattice-lab

# Rank 84, order-43 search. Use --stats to inspect the traversal without resuming.
python3 q43graph.py --workers 4 --round 0 >> logs/q43main.log 2>&1

# Rank 96, SL₂(13) search.
python3 Q13fast.py >> logs/Q13fast.log 2>&1
```
