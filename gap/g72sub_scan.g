# Feasibility table: for every pair (H1, H2) of subgroup classes of L2(7) and SL2(25) and p = 5, 7, the composition
# factors of Gamma72/p under H1 x H2 and whether a multiset A of factors with A + A^* inside them has dimension
# 17 / 16 (p = 5) or 14 (p = 7).  (Necessary for an invariant totally isotropic subspace of that dimension.)
Read("/home/user/e-type/gap/g72sub_lib.g");
out := "/home/user/e-type/results/g72sub_feasible.txt";
PrintTo(out, "# i1 |H1| H1 ; i2 |H2| H2 ; p ; feasible target dims ; factors [dim,mult]\n");
C1 := List(ConjugacyClassesSubgroups(L7), Representative);; C2 := List(ConjugacyClassesSubgroups(PL.P), Representative);;
Print(Length(C1), " classes in L2(7), ", Length(C2), " in SL2(25)\n");
for i1 in [1 .. Length(C1)] do for i2 in [1 .. Length(C2)] do
  if Size(C1[i1]) * Size(C2[i2]) = 1 then continue; fi;
  for p in [5, 7] do
    gens := ModGens(MatsOf(PB, C1[i1]), MatsOf(PL, C2[i2]), [], p);
    r := FeasibleDims(gens, p, 17);
    if p = 5 then tg := Intersection(r.dims, [16, 17]); else tg := Intersection(r.dims, [14]); fi;
    AppendTo(out, i1, " ", Size(C1[i1]), " ", StructureDescription(C1[i1]), " ; ", i2, " ", Size(C2[i2]), " ", StructureDescription(C2[i2]), " ; ", p, " ; ", tg, " ; ", r.factors, "\n");
  od;
od; od;
Print("done\n");
