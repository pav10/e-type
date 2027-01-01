LoadPackage("ctbllib");
# 3^4 : CO4^-(3) as affine permutation group on F3^4
Om := GO(-1, 4, 3); CO := Normalizer(GL(4, 3), Om);
Print("|CO| = ", Size(CO), "\n");
vecs := Elements(GF(3)^4);
tr := List(IdentityMat(4, GF(3)), e -> PermList(List(vecs, v -> Position(vecs, v + e))));
lin := List(GeneratorsOfGroup(CO), g -> PermList(List(vecs, v -> Position(vecs, v * g))));
G := Group(Concatenation(tr, lin)); Print("|G| = ", Size(G), "\n");
tG := CharacterTable(G); tL := CharacterTable("3^4.A6.D8");
trn := TransformingPermutationsCharacterTables(tG, tL); Print("table match: ", trn <> fail, "\n");
GGENS := GeneratorsOfGroup(G);
PrintTo("/home/user/e-type/research/rank84-rank96/routeA/a6_3a6_group.g", "GGENS := ", GGENS, ";\n");
QUIT;
