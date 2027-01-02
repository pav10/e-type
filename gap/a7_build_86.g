# Route A, A7: concrete groups for the 86 (2^6 family, perfect groups of order 1658880, 2^6.U4(2).2 in N_S54, 3^4:(M10 x <-1>), parabolic of G2(4).2 = PrimitiveGroup(416,4)); three scripts concatenated.
LoadPackage("ctbllib");
Save := function(G, tag) PrintTo(Concatenation("/home/user/e-type/research/rank84-rank96/routeA/a7_group_", tag, ".g"), "GGENS := ", GeneratorsOfGroup(G), ";\n"); end;
Chk := function(G, nm) local r; r := TransformingPermutationsCharacterTables(CharacterTable(G), CharacterTable(nm)) <> fail; Print(nm, " match ", r, "\n"); return r; end;
vecs := Elements(GF(2)^6);
O := GO(-1, 6, 2);
A := Group(Concatenation(List(IdentityMat(6, GF(2)), e -> PermList(List(vecs, v -> Position(vecs, v + e)))), List(GeneratorsOfGroup(O), g -> PermList(List(vecs, v -> Position(vecs, v * g))))));
if Chk(A, "2^6:U4(2).2") then Save(A, "64s"); fi;
P1 := PerfectGroup(IsPermGroup, 1658880, 1); P2 := PerfectGroup(IsPermGroup, 1658880, 2);
if Chk(P1, "P50/G1/L1/V1/ext2") then Save(P1, "p50"); fi;
if Chk(P2, "2^6.U4(2)") then Save(P2, "64n"); fi;
N := Normalizer(SymmetricGroup(54), P2); Print("normalizer order ", Size(N) / Size(P2), "\n");
if Size(N) = 2 * Size(P2) and Chk(N, "2^6.U4(2).2") then Save(N, "64n2"); fi;
# 3^4:(M10 x <-1>)
Om := GO(-1, 4, 3); CO := Normalizer(GL(4, 3), Om);
M := First(List(ConjugacyClassesSubgroups(CO), Representative), H -> Size(H) = 720 and not IsAbelian(H) and IsomorphismGroups(H, MathieuGroup(10)) <> fail);
M2 := ClosureGroup(M, -One(M)); Print("|M10 x 2| = ", Size(M2), "\n");
v3 := Elements(GF(3)^4);
B := Group(Concatenation(List(IdentityMat(4, GF(3)), e -> PermList(List(v3, v -> Position(v3, v + e)))), List(GeneratorsOfGroup(M2), g -> PermList(List(v3, v -> Position(v3, v * g))))));
if Chk(B, "3^4:(M10x2)") then Save(B, "3m10"); fi;
QUIT;
LoadPackage("ctbllib"); P2 := PerfectGroup(IsPermGroup, 1658880, 2); N := Normalizer(SymmetricGroup(54), P2);
hom := NaturalHomomorphismByNormalSubgroup(N, P2); Q := Image(hom); Print(StructureDescription(Q), "\n");
for U in Filtered(List(ConjugacyClassesSubgroups(Q), Representative), U -> Size(U) = 2) do
  H := PreImage(hom, U);
  r := TransformingPermutationsCharacterTables(CharacterTable(H), CharacterTable("2^6.U4(2).2")) <> fail; Print("candidate match ", r, "\n");
  if r then PrintTo("/home/user/e-type/research/rank84-rank96/routeA/a7_group_64n2.g", "GGENS := ", GeneratorsOfGroup(H), ";\n"); break; fi;
od; QUIT;
LoadPackage("ctbllib");
n := NrPrimitiveGroups(416); cand := Filtered([1..n], i -> Size(PrimitiveGroup(416, i)) = 2 * 251596800);
Print("G2(4).2 candidates: ", cand, "\n");
G := PrimitiveGroup(416, cand[1]);
P := SylowSubgroup(G, 2); Print("|P| = ", Size(P), "\n");
tt := CharacterTable("2^(4+6):(A5x3):2"); found := false;
for ZZ in [Centre(P), Centre(DerivedSubgroup(P))] do
  N := Normalizer(G, ZZ); Print("normalizer order ", Size(N), "\n");
  for M in Concatenation([N], List(MaximalSubgroupClassReps(N), x -> x)) do
    if Size(M) = 368640 and TransformingPermutationsCharacterTables(CharacterTable(M), tt) <> fail then
      M := Image(SmallerDegreePermutationRepresentation(M));
      PrintTo("/home/user/e-type/research/rank84-rank96/routeA/a7_group_a5x3.g", "GGENS := ", GeneratorsOfGroup(M), ";\n"); Print("FOUND degree ", NrMovedPoints(M), "\n"); found := true; break;
    fi;
  od;
  if found then break; fi;
od;
if not found then
  for M in MaximalSubgroupClassReps(G) do Print("max ", Size(M), "\n");
    if Size(M) = 368640 and TransformingPermutationsCharacterTables(CharacterTable(M), tt) <> fail then
      M := Image(SmallerDegreePermutationRepresentation(M));
      PrintTo("/home/user/e-type/research/rank84-rank96/routeA/a7_group_a5x3.g", "GGENS := ", GeneratorsOfGroup(M), ";\n"); Print("FOUND (max) degree ", NrMovedPoints(M), "\n"); break; fi;
  od;
fi;
QUIT;
