# Restriction of the rank-84 U₃(3).2 candidates

Restrict the 231 saved ordinary extension characters to the base group
using the unique ordinary class fusion from GAP. The 26 lattice-level
exclusions at the base group remove 195 extension characters. The
31 remaining extension characters with mixed restriction lie over
11 distinct base characters. Five more restrict to six copies of the
degree-14 irreducible and fall outside the mixed base test.

For the 31 mixed-over-base rows, the verifier restricts each possible
characteristic-three radical composition vector using the Brauer
matrix. Restriction is exact, so the resulting vector must occur on
the base list. The negative dimension for the inner involution must
also give a 3-exponent compatible with the two eigenspace theta tests,
the common 2-primary gluing size and the order-eight gluing bound.
This trims the number of radical choices from 581 to 269, counted
across the 31 rows. Every row keeps at least one choice. The reserved
isotypic rows are reported separately.

The counts are for necessary character and factor conditions. Row
indices in restriction-results.json are zero-based. The extension
indices refer to the U3(3).2 array of final-candidates.json from the
prior screen. The base indices refer to its U3(3) array.

    gap -A -T -q -r -x 4096 tables.g > regenerated.log
    cmp tables.log regenerated.log
    python3 -B verify.py /path/to/rank84-nonisotypic /path/to/rank84-u3-lattice-tests
