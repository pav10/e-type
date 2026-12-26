# U3(3) lattice tests rerun with sharper Hermite constants

`python3 rerun.py ce` and `python3 rerun.py lp` (about 90 s each) rerun `../lattice-tests` on temporary copies with
patched Hermite constants; logs `ce.log`, `lp.log`.

| mode | constants | effect |
|---|---|---|
| ce (rigorous) | exact gamma_24 = 4; Cohn-Elkies Table 3 (arXiv math/0110009, +1e-5) for 9 <= d <= 36 | only the rank-30 3A fixed-lattice list loses t = 33; **22 survivors unchanged** |
| lp (not rigorous) | also gamma_40 <= 5.87, gamma_44 <= 6.3348, gamma_48 <= 6.7912 (numerical LP data of Afkhami-Jeddi et al. 2020) | intermediate theta lists shrink; **22 survivors unchanged** |

The involution eigenlattices have ranks 36-48, above the Cohn-Elkies table; the 2020 LP values there are numerical
(the authors state the table could be made rigorous by verifying positivity, which was not done), so they were used
only to test sensitivity.  Even with them nothing moves: the 22 U3(3) survivors are held by the theta and gluing
conditions, not by the Hermite constants.  The U3(3).2 restriction screen (`../extension`) reads the same theta lists,
which are unchanged in the rigorous mode, so it is unaffected too.
