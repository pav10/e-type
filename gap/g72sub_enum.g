# Enumerate invariant totally isotropic subspaces of Gamma72/p (dimension <= dmax) for the pairs (H1, H2) that pass
# the composition-factor test, largest groups first.  PP (prime), CAP, and PAIRS = list of [i1, |H1|, i2, |H2|] are set by the
# caller (scripts/g72sub_driver.py writes a small header file).  Output: summary lines and candidate subspaces.
Read("/home/user/e-type/gap/g72sub_lib.g");
C1 := List(ConjugacyClassesSubgroups(L7), Representative);; C2 := List(ConjugacyClassesSubgroups(PL.P), Representative);;
if PP = 5 then targets := [16, 17]; else targets := [14]; fi;
for pr in PAIRS do
  i1 := pr[1]; i2 := pr[3]; t := Runtime();
  if Size(C1[i1]) <> pr[2] or Size(C2[i2]) <> pr[4] then Error("class numbering changed"); fi;
  gens := ModGens(MatsOf(PB, C1[i1]), MatsOf(PL, C2[i2]), [], PP);
  r := EnumIso(gens, PP, Maximum(targets), CAP);
  cnt := Collected(List(r.subs, Length));
  AppendTo(SUMFILE, PP, " ; ", i1, " ", Size(C1[i1]), " ; ", i2, " ", Size(C2[i2]), " ; complete ", r.complete, " ; by dimension ", cnt, " ; ", Runtime() - t, "ms\n");
  WriteSubs(CANDFILE, Concatenation("p", String(PP), "_", String(i1), "_", String(i2)), PP, Filtered(r.subs, W -> Length(W) in targets));
od;
Print("done\n");
