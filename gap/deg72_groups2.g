# Second list of groups with a faithful rational representation of degree 72 (see gap/deg72_groups.g for the first).
# usage: gap -q -c 'WHICH := "SL2_13";' gap/deg72_groups2.g     (writes results/glat_<name>_<k>.json)
# Each task: [constructor, degree, field degree, library table name or fail].
Read("gap/glattice2.g");
ThirdIndex2 := function(G)       # G/G' = 2^2: the index-2 subgroup that is not one of the two "obvious" ones is picked by the caller
  local hom, Q;
  hom := NaturalHomomorphismByNormalSubgroup(G, DerivedSubgroup(G)); Q := Image(hom);
  return List(Filtered(NormalSubgroups(Q), N -> Index(Q, N) = 2), N -> PreImage(hom, N));
end;
Ext3_14 := function() return ExtraspecialGroup(3^5, "+"); end;
TASKS := rec(
  SL2_13 := [function() return PermRep(SL(2,13)); end, 12, 3, "2.L2(13)"],
  SL2_5xA5 := [function() return DirectProduct(PermRep(SL(2,5)), AlternatingGroup(5)); end, 18, 2, "2.A5xA5"],
  # 2.L2(19).2: matrices of determinant +-1 in GL(2,19) (the other candidate is the isoclinic group below)
  2L2_19_2a := [function() return PermRep(Group(Concatenation(GeneratorsOfGroup(SL(2,19)), [[[-1,0],[0,1]] * One(GF(19))]))); end, 18, 2, "2.L2(19).2"],
  2L2_19_2b := [function() local i, o, G; i := Z(361)^90; o := One(GF(361));
      G := Group(Concatenation(List(GeneratorsOfGroup(SL(2,19)), g -> List(g, r -> List(r, x -> x * o))), [[[i,0],[0,-i]] * o]));
      return Action(G, Orbit(G, [1,0] * o, OnRight), OnRight); end, 18, 2, "2.L2(19).2"],
  A7L2_7_2 := [function() local G, L; G := DirectProduct(SymmetricGroup(7), PGL(2,7)); L := ThirdIndex2(G);
      return First(L, U -> Size(DerivedSubgroup(U)) = Size(U) / 2 and not IsSubgroup(U, Image(Embedding(G, 1))) and not IsSubgroup(U, Image(Embedding(G, 2)))); end, 36, 2, "(A7xL2(7)):2"],
  S44M2a := [function() local M; M := Filtered(MaximalSubgroupClassReps(PSp(4,4)), U -> Size(U) = 11520); return M[1]; end, 36, 2, "2^6:(3xA5)"],
  S44M2b := [function() local M; M := Filtered(MaximalSubgroupClassReps(PSp(4,4)), U -> Size(U) = 11520); return M[2]; end, 36, 2, "2^6:(3xA5)"],
  2A7x3 := [function() return DirectProduct(PermRep(PerfectGroup(5040, 1)), CyclicGroup(IsPermGroup, 3)); end, 36, 2, "2.A7x3"],
  A6xPGammaL2_8 := [function() return DirectProduct(AlternatingGroup(6), PGammaL(2,8)); end, 72, 1, "A6xL2(8):3"],
  S4xU4_2_2 := [function() return DirectProduct(SymmetricGroup(4), First(AllPrimitiveGroups(NrMovedPoints, 27), g -> Size(g) = 51840)); end, 72, 1, "S4xU4(2).2"],
  3p5U4_2 := [function() return First(AllPrimitiveGroups(NrMovedPoints, 243), g -> Size(g) = 6298560); end, 72, 1, "3^5:U4(2)"],
  S3xJ2_2 := [function() return DirectProduct(SymmetricGroup(3), First(AllPrimitiveGroups(NrMovedPoints, 100), g -> Size(g) = 1209600)); end, 72, 1, "S3xJ2.2"],
  # Isoclinic(L2(13).2 x 2): the index-2 subgroup of PGL2(13) x 4 other than PGL2(13) x 2 and L2(13) x 4
  IsoPGL2_13x2 := [function() local G, L; G := DirectProduct(PGL(2,13), CyclicGroup(IsPermGroup, 4)); L := Filtered(MaximalSubgroupClassReps(G), U -> Index(G, U) = 2);
      return First(L, U -> Size(Centre(U)) = 2 and Size(DerivedSubgroup(U)) = 1092 and not IsSubgroup(U, Image(Embedding(G, 1)))); end, 12, 6, "Isoclinic(L2(13).2x2)"]
);
TASKS.6A7 := [function() return PermRep(PerfectGroup(15120, 1)); end, 36, 2, "6.A7"];
TASKS.4L3_4a := [function() return PermRep(PerfectGroup(80640, 3)); end, 36, 2, "4_2.L3(4)"];
TASKS.4L3_4b := [function() return PermRep(PerfectGroup(80640, 4)); end, 36, 2, "4_2.L3(4)"];
TASKS.6L3_4 := [function() return PermRep(PerfectGroup(120960, 2)); end, 36, 2, "6.L3(4)"];
TASKS.sl25ex_a := [function() return PermRep(PerfectGroup(29160, 1)); end, 18, 4, "sl25ex"];
TASKS.sl25ex_b := [function() return PermRep(PerfectGroup(29160, 2)); end, 18, 4, "sl25ex"];
TASKS.sl25ex_c := [function() return PermRep(PerfectGroup(29160, 3)); end, 18, 4, "sl25ex"];
# 3^(1+4):4A5.  Aut(3^(1+4)_+) = 3^4:GSp4(3); the centraliser C of an involution t inverting E/Z(E) is a complement GSp4(3).
# Sp4(3) has two classes of subgroups SL2(5); K = <SL2(5), w> with w of order 4 centralising it, w^2 = t, w outside Sp4(3).
Ext4A5 := function(which)
  local Ex, A, iso, P, inn, hom, Q, z, t, C, D, cl, U, ZC, w, K, S;
  Ex := ExtraspecialGroup(3^5, "+"); A := AutomorphismGroup(Ex);
  iso := IsomorphismPermGroup(A); P := Image(iso, A); inn := Image(iso, InnerAutomorphismsAutomorphismGroup(A));
  hom := NaturalHomomorphismByNormalSubgroup(P, inn); Q := Image(hom);
  z := First(Centre(Q), x -> Order(x) = 2); t := First(PreImages(hom, z), x -> Order(x) = 2);
  C := Centralizer(P, t); D := DerivedSubgroup(C);
  cl := Filtered(List(ConjugacyClassesSubgroups(D), Representative), U -> Size(U) = 120 and IsPerfectGroup(U));
  U := cl[which]; ZC := Centralizer(C, U);
  Print("# centraliser of SL2(5) in GSp4(3): order ", Size(ZC), "\n");
  w := First(Elements(ZC), x -> Order(x) = 4 and x^2 = t and not x in D);
  if w = fail then return fail; fi;
  K := ClosureGroup(U, w);
  S := SemidirectProduct(K, GroupHomomorphismByImagesNC(K, A, GeneratorsOfGroup(K), List(GeneratorsOfGroup(K), x -> PreImagesRepresentative(iso, x))), Ex);
  return PermRep(S);
end;
TASKS.3p14_4A5_a := [function() return Ext4A5(1); end, 36, 2, "3^(1+4):4A5"];
TASKS.3p14_4A5_b := [function() return Ext4A5(2); end, 36, 2, "3^(1+4):4A5"];
# 2.(2xA7) = 4 o 2.A7 (central product), 2.U4(2).2 (two isoclinic candidates in GL(4,9)), 2^6:(3xA5):2 < S4(4).2
TASKS.4o2A7 := [function() local A, C, G, z, c; A := PermRep(PerfectGroup(5040, 1)); C := CyclicGroup(IsPermGroup, 4); G := DirectProduct(A, C);
    z := Image(Embedding(G, 1), First(Centre(A), x -> Order(x) = 2)); c := Image(Embedding(G, 2), C.1^2);
    return PermRep(G / Subgroup(G, [z * c])); end, 36, 2, "2.(2xA7)"];
TASKS.GSp4_3a := [function() local o, J, g, G; o := One(GF(3)); G := SP(4,3); J := InvariantBilinearForm(G).matrix;
    g := First(Elements(GL(4,3)), x -> x * J * TransposedMat(x) = -J); return PermRep(Group(Concatenation(GeneratorsOfGroup(G), [g]))); end, 72, 1, "2.U4(2).2"];
TASKS.GSp4_3b := [function() local o, J, g, G, i; o := One(GF(9)); i := Z(9)^2; G := SP(4,3); J := InvariantBilinearForm(G).matrix;
    g := First(Elements(GL(4,3)), x -> x * J * TransposedMat(x) = -J);
    G := Group(Concatenation(List(GeneratorsOfGroup(G), x -> List(x, r -> List(r, y -> y * o))), [List(g, r -> List(r, y -> y * i))]));
    return PermRep(Action(G, Orbit(G, [1,0,0,0] * o, OnRight), OnRight)); end, 72, 1, "2.U4(2).2"];
TASKS.S44_2M3 := [function() local S, A, P, M; S := PSp(4,4); A := AutomorphismGroup(S); P := Image(IsomorphismPermGroup(A));
    M := Filtered(List(ConjugacyClassesSubgroups(SylowSubgroup(P, 2)), Representative), U -> false);
    return First(Filtered(MaximalSubgroupClassReps(First(MaximalSubgroupClassReps(P), U -> Index(P, U) = 2 and ForAny(MaximalSubgroupClassReps(U), V -> Size(V) = 23040))), V -> Size(V) = 23040)); end, 72, 1, "2^6:(3xA5):2"];
if IsBound(EXTRA) then Read(EXTRA); fi;
t := TASKS.(WHICH);
G := t[1]();
if G = fail then Print("# ", WHICH, ": construction failed\n"); QuitGap(); fi;
Print("# ", WHICH, ": order ", Size(G), ", degree ", NrMovedPoints(G), "\n");
if t[4] <> fail then Print("# table equals library table ", t[4], ": ", CheckTable(G, t[4]), "\n"); fi;
k := 1;
repeat
  r := BuildLattice(G, t[2], t[3], k, Concatenation("results/glat_", WHICH, "_", String(k), ".json"));
  if r = "nosub" and Length(EXTRASUBS) = 0 and Size(G) <= 200000 then      # second try with all subgroups
    EXTRASUBS := List(ConjugacyClassesSubgroups(G), Representative);
    Print("# retry with all ", Length(EXTRASUBS), " classes of subgroups\n");
    r := BuildLattice(G, t[2], t[3], k, Concatenation("results/glat_", WHICH, "_", String(k), ".json"));
  fi;
  k := k + 1;
until r <> true and r <> "nosub";
QUIT;
