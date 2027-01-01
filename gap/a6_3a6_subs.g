LoadPackage("ctbllib"); Read("/home/user/e-type/research/rank84-rank96/routeA/a6_3a6_group.g");
G := Group(GGENS); tG := CharacterTable(G); tL := CharacterTable("3^4.A6.D8");
trn := TransformingPermutationsCharacterTables(tG, tL);
LibOnG := k -> Permuted(ValuesOfClassFunction(Irr(tL)[k]), trn.columns^-1);
Om := GO(-1, 4, 3); CO := Normalizer(GL(4, 3), Om); vecs := Elements(GF(3)^4);
Transl := Group(List(IdentityMat(4, GF(3)), e -> PermList(List(vecs, v -> Position(vecs, v + e)))));
toP := g -> PermList(List(vecs, v -> Position(vecs, v * g)));
found := [];
for f in List(Orbits(CO, Filtered(GF(3)^4, x -> not IsZero(x)), function(x, g) return g^-1 * x; end), o -> o[1]) do
  Sf := Stabilizer(CO, f, function(x, g) return g^-1 * x; end);
  z0 := Position(vecs, Zero(GF(3)^4)); kerT := Filtered(Elements(Transl), t -> IsZero(vecs[z0^t] * f));
  T0 := Group(Concatenation(GeneratorsOfGroup(Transl), List(GeneratorsOfGroup(Sf), toP)));
  Print("functional orbit size ", Size(CO) / Size(Sf), "  index ", Index(G, T0), "\n");
  for cl in ConjugacyClassesSubgroups(Sf) do
    S1 := Representative(cl);
    U := Group(Concatenation(kerT, List(GeneratorsOfGroup(S1), toP), [()]));
    pc := PermutationCharacter(G, U);
    m := List([33, 34], k -> ScalarProduct(tG, pc, ClassFunction(tG, LibOnG(k))));
    if m <> [0, 0] and Index(G, U) <= 2000 then Print("  index ", Index(G, U), " |S1| ", Size(S1), " multiplicities of chi33, chi34: ", m, "\n"); Add(found, [Index(G, U), m, GeneratorsOfGroup(U)]); fi;
  od;
od;
PrintTo("/home/user/e-type/research/rank84-rank96/routeA/a6_3a6_subs.g", "FOUND := ", found, ";\n");
QUIT;
