# Build 2x2.M12 = C2 x 2.M12 (perfect group library) as a permutation group; table checked against the library.
LoadPackage("ctbllib");
nr := NumberPerfectGroups(190080); Print("perfect groups of order 190080: ", nr, "\n");
H := fail;
for i in [1..nr] do P := PerfectGroup(IsPermGroup, 190080, i); if Size(Centre(P)) = 2 then H := P; fi; od;
H := Image(SmallerDegreePermutationRepresentation(H)); Print("2.M12 degree ", NrMovedPoints(H), "\n");
G := DirectProduct(Group((1,2)), H); G := Image(SmallerDegreePermutationRepresentation(G));
tG := CharacterTable(G); tL := CharacterTable("2x2.M12"); trn := TransformingPermutationsCharacterTables(tG, tL);
Print("degree ", NrMovedPoints(G), " table match ", trn <> fail, "\n");
PrintTo("/home/user/e-type/research/rank84-rank96/routeA/a6_m12_group.g", "GGENS := ", GeneratorsOfGroup(G), ";\n");
QUIT;
