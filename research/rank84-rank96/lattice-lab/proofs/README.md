# Fixed-space and normalizer calculations

All conclusions are conditional on the indicated symmetry. The existence of the two target lattices is unresolved by these calculations. See frobenius-groups.md for C₄₃:C₂₁ and C₁₇:C₁₆, fixed-spaces.md for Sylow 7 and the quaternion normalizer, and u3.md for the degree-42 pair.

Run from this directory with ordinary Python 3.10 or later, with assertions enabled.

    python3 check_fixed.py
    python3 check_seven.py
    python3 check_u3.py
    python3 check_17_bound.py
    python3 check_17.py
    python3 check_43.py

The checks read the JSON files in this directory. Mathematical descent, group identifications and external bounds are explained in the notes. The scripts check the finite cases and arithmetic, without rerunning lattice reduction.
