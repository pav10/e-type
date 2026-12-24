# Module-theoretic families: subspaces invariant under multiplication by alpha (Z[alpha]-sublattices), by zeta_13
# (the stored Z), by both (O_E-sublattices, E = Q(zeta_13, sqrt-7)), possibly together with group elements.
# (W^perp is again invariant because the adjoint of alpha is 1 - alpha.)  alpha is not an isometry; only its action on Gamma72/p is used.  JOBS2 = list of [name, p, d, count]; CANDFILE, SUMFILE.
Read("/home/user/e-type/gap/g72sub_lib.g");
RawLift := function(g1, g2) local g; g := BUi * KroneckerProduct(g1, g2) * BUmat; if not ForAll(Flat(g), IsInt) then Error("not integral"); fi; return g; end;
AlphaM := RawLift(I6, JLeech);;
if AlphaM <> RawLift(JBarnes, I24) then Error("alpha is not well defined on the tensor product"); fi;
if AlphaM^2 - AlphaM + 2 * IdentityMat(72) <> 0 * IdentityMat(72) then Error("alpha^2 - alpha + 2 <> 0"); fi;
ElOrd := function(pc, U, o) return Image(pc.hom, First(Elements(U), x -> Order(x) = o)); end;
Z13 := Lift(I6, ElOrd(PL, PL.P, 13));; a3 := ElOrd(PB, L7, 3);; a2 := ElOrd(PB, L7, 2);; a7 := ElOrd(PB, L7, 7);; a4 := ElOrd(PB, L7, 4);;
b3 := ElOrd(PL, PL.P, 3);; b4 := ElOrd(PL, PL.P, 4);; b5 := ElOrd(PL, PL.P, 5);;
FAM := rec( alpha := [AlphaM], OE := [AlphaM, Z13], zeta := [Z13], alpha_a3 := [AlphaM, Lift(a3, I24)], alpha_a2 := [AlphaM, Lift(a2, I24)],
  alpha_a4 := [AlphaM, Lift(a4, I24)], alpha_a7 := [AlphaM, Lift(a7, I24)], alpha_b3 := [AlphaM, Lift(I6, b3)], alpha_b4 := [AlphaM, Lift(I6, b4)],
  alpha_b5 := [AlphaM, Lift(I6, b5)], OE_a2 := [AlphaM, Z13, Lift(a2, I24)], OE_a3 := [AlphaM, Z13, Lift(a3, I24)], zeta_a3 := [Z13, Lift(a3, I24)],
  zeta_a2 := [Z13, Lift(a2, I24)], zeta_a4 := [Z13, Lift(a4, I24)] );;
for jb in JOBS2 do
  t := Runtime(); p := jb[2]; d := jb[3];
  gens := List(FAM.(jb[1]), g -> TransposedMat(g) * One(GF(p)));
  cf := List(MTX.CollectedFactors(GModuleByMats(gens, GF(p))), x -> [MTX.Dimension(x[1]), x[2]]);
  got := [];
  if true then
    for k in [1 .. jb[4]] do W := RandomIso(gens, p, d, 6); if W = fail then break; fi; Add(got, W); od;
  fi;
  lab := Concatenation("p", String(p), "_", jb[1]);
  WriteSubs(CANDFILE, lab, p, got);
  AppendTo(SUMFILE, lab, " ", d, " factors ", cf, " samples ", Length(got), " of ", jb[4], " ", Runtime() - t, "ms\n");
od;
Print("done\n");
