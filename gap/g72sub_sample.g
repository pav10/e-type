# Random invariant totally isotropic subspaces.  The caller sets JOBS = list of [i1, |H1|, i2, |H2|, p, d, count],
# CANDFILE, SUMFILE.  i2 = 0 with i1 = -k selects the special (non-product) group number k of SPECIAL below.
Read("/home/user/e-type/gap/g72sub_lib.g");
C1 := List(ConjugacyClassesSubgroups(L7), Representative);; C2 := List(ConjugacyClassesSubgroups(PL.P), Representative);;
ElOrd := function(pc, U, o) return Image(pc.hom, First(Elements(U), x -> Order(x) = o)); end;
a2 := ElOrd(PB, L7, 2);; a3 := ElOrd(PB, L7, 3);; a4 := ElOrd(PB, L7, 4);; a7 := ElOrd(PB, L7, 7);;
b3 := ElOrd(PL, PL.P, 3);; b4 := ElOrd(PL, PL.P, 4);; b5 := ElOrd(PL, PL.P, 5);; b8 := ElOrd(PL, PL.P, 8);; b12 := ElOrd(PL, PL.P, 12);; b24 := ElOrd(PL, PL.P, 24);;
SPECIAL := [ ["anti", [AntiElt]], ["a3xb3", [Lift(a3, b3)]], ["a2xb4", [Lift(a2, b4)]], ["a4xb4", [Lift(a4, b4)]], ["a4xb8", [Lift(a4, b8)]],
  ["a3xb5", [Lift(a3, b5)]], ["a2xb5", [Lift(a2, b5)]], ["a7xb3", [Lift(a7, b3)]], ["a7xb5", [Lift(a7, b5)]], ["a3xb12", [Lift(a3, b12)]],
  ["a4xb24", [Lift(a4, b24)]], ["a3xb24", [Lift(a3, b24)]], ["anti+a3xb3", [AntiElt, Lift(a3, b3)]], ["a7xb24", [Lift(a7, b24)]], ["a7xb8", [Lift(a7, b8)]] ];;
for jb in JOBS do
  t := Runtime(); p := jb[5]; d := jb[6];
  if jb[1] < 0 then
    gens := List(SPECIAL[-jb[1]][2], g -> TransposedMat(g) * One(GF(p))); lab := Concatenation("p", String(p), "_", SPECIAL[-jb[1]][1]);
  else
    if Size(C1[jb[1]]) <> jb[2] or Size(C2[jb[3]]) <> jb[4] then Error("class numbering changed"); fi;
    gens := ModGens(MatsOf(PB, C1[jb[1]]), MatsOf(PL, C2[jb[3]]), [], p); lab := Concatenation("p", String(p), "_", String(jb[1]), "_", String(jb[3]));
  fi;
  got := [];
  for k in [1 .. jb[7]] do W := RandomIso(gens, p, d, 6); if W = fail then break; fi; Add(got, W); od;
  WriteSubs(CANDFILE, lab, p, got);
  AppendTo(SUMFILE, lab, " ", d, " samples ", Length(got), " of ", jb[7], " ", Runtime() - t, "ms\n");
od;
Print("done\n");
