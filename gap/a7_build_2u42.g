LoadPackage("ctbllib");
# 3^4:(M10x2) inside 3^4.A6.D8
Read("/home/user/e-type/research/rank84-rank96/routeA/a6_3a6_group.g"); G0 := Group(GGENS); tM := CharacterTable("3^4:(M10x2)");
for H in List(Filtered(NormalSubgroups(G0), N -> Index(G0, N) = 2)) do
  tr := TransformingPermutationsCharacterTables(CharacterTable(H), tM);
  if tr <> fail then PrintTo("/home/user/e-type/research/rank84-rank96/routeA/a7_group_3m10.g", "GGENS := ", GeneratorsOfGroup(H), ";\n"); Print("3^4:(M10x2) found\n"); fi;
od;
# 2.U4(2).2 as CSp(4,3)
S := Sp(4, 3); C := Normalizer(GL(4, 3), S); Print("|CSp(4,3)| = ", Size(C), "\n");
vecs := Filtered(Elements(GF(3)^4), v -> not IsZero(v));
P := Image(ActionHomomorphism(C, vecs, OnRight)); P := Image(SmallerDegreePermutationRepresentation(P));
for nm in ["2.U4(2).2", "Isoclinic(2.U4(2).2)"] do
  t := CharacterTable(nm); if t <> fail then Print(nm, " match: ", TransformingPermutationsCharacterTables(CharacterTable(P), t) <> fail, "\n"); fi;
od;
PrintTo("/home/user/e-type/research/rank84-rank96/routeA/a7_group_2u42.g", "GGENS := ", GeneratorsOfGroup(P), ";\n");
# (3x2.U4(2)):2 = diagonal index 2 in S3 x (2.U4(2).2-type)
D := DerivedSubgroup(P); n := LargestMovedPoint(P);
out := First(GeneratorsOfGroup(P), g -> not g in D);
G := Group(Concatenation(GeneratorsOfGroup(D), [(n+1, n+2, n+3), out * (n+1, n+2)]));
Print("(3x2.U4(2)):2 candidate order ", Size(G), " match: ", TransformingPermutationsCharacterTables(CharacterTable(G), CharacterTable("(3x2.U4(2)):2")) <> fail, "\n");
PrintTo("/home/user/e-type/research/rank84-rank96/routeA/a7_group_32u42.g", "GGENS := ", GeneratorsOfGroup(G), ";\n");
QUIT;
