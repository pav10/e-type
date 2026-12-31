# Route A, A6c positive control: L = N (x) Z^2 contains N(5)+N(5) with 5-glue (graph of phi, phi^2 = -1); GlueTest must find it,
# and must reject a wrong target.  All 8 cases pass.
Read("/home/user/e-type/gap/a6_d10_mod5.g");
ok25 := A -> ForAll(Flat(A), x -> DenominatorRat(x) mod 5 <> 0) and ForAll(Flat(25 * A^-1), x -> DenominatorRat(x) mod 5 <> 0);
for k in [67, 26, 106] do
  for L in LatsFor(k) do
    for v in [-3..3] do
      lam0 := 5^v;
      if not ok25(lam0 * L.FN) or not ok25(5 * lam0 * L.FN) then continue; fi;
      c0 := CompData(k, L, lam0);
      if c0.W.dim = 0 or RankMat(c0.mu) > 0 then continue; fi;
      c5 := CompData(k, L, 5 * lam0);
      Print(k, " lattice, lam0 = ", lam0, ": D elementary dim ", c0.dimD, "; N(5 lam0) dimD ", c5.dimD,
            "; control (must glue): ", GlueTest([c5, c5], 2 * c0.dimD) <> fail,
            "; wrong target (must fail): ", GlueTest([c5, c5], 2 * c0.dimD - 2) <> fail, "\n");
    od;
  od;
od;
QUIT;
