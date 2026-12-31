# Route A, A6e: explicit 2^(1+6)_-.2^4.A5.  N = normaliser of 2^(1+6)_- (= Q8 o D8 o D8 on F_3^8) in GL(8,3), via intertwiners for
# Aut(E) = E.O6-(2); the untwisted preimage H of 2^4:A5 in N' does NOT match the library; the twist by the Sp4(3) cocycle
# (fibre product with Sp4(3), modulo the diagonal centre) does.  Writes routeA/a6_e2_group.g.
LoadPackage("ctbllib");
F := GF(3); o := One(F);
qi := [[0,1],[-1,0]] * o; qj := [[1,1],[1,-1]] * o; da := [[0,1],[1,0]] * o; db := [[1,0],[0,-1]] * o; I2 := IdentityMat(2, F);
K3 := function(a, b, c) return KroneckerProduct(KroneckerProduct(a, b), c); end;
gE := [K3(qi, I2, I2), K3(qj, I2, I2), K3(I2, da, I2), K3(I2, db, I2), K3(I2, I2, da), K3(I2, I2, db)];
Ex := Group(gE); Print("|E| = ", Size(Ex), " extraspecial minus: ", IdGroup(Ex) = IdGroup(ExtraspecialGroup(2^7, "-")), "\n");
A := AutomorphismGroup(Ex); Print("|Aut E| = ", Size(A), "\n");
Intertwiner := function(a)
  local n, eqs, x, y, sol, M, i, j, k, l;
  n := 8;
  # unknown M (n x n), equations M * x = a(x) * M for x in gE  (row convention irrelevant: both sides linear in M)
  eqs := [];
  for x in gE do
    y := Image(a, x);
    for i in [1..n] do for j in [1..n] do
      # (M x)_{ij} - (y M)_{ij} = sum_k M_{ik} x_{kj} - sum_k y_{ik} M_{kj}
      Add(eqs, List([1..n^2], function(t) local r, c, v; r := QuoInt(t - 1, n) + 1; c := (t - 1) mod n + 1; v := Zero(F);
        if r = i then v := v + x[c][j]; fi; if c = j then v := v - y[i][r]; fi; return v; end));
    od; od;
  od;
  sol := NullspaceMat(TransposedMat(eqs));
  if Length(sol) <> 1 then Error("intertwiner space dim ", Length(sol)); fi;
  M := List([1..n], i -> sol[1]{[(i-1)*n+1..i*n]});
  return M;
end;
Ms := List(GeneratorsOfGroup(A), Intertwiner);
N := Group(Concatenation(gE, Ms)); Print("|N| = ", Size(N), " = 128 * ", Size(N) / 128, "\n");
isoN := IsomorphismPermGroup(N); NP := Image(isoN); NP := Image(SmallerDegreePermutationRepresentation(NP));
Print("perm degree ", NrMovedPoints(NP), " |O_2| = ", Size(PCore(NP, 2)), " |N'| = ", Size(DerivedSubgroup(NP)), "\n");
Nd := DerivedSubgroup(NP);
EP := Image(isoN, Ex);
EP := Image(SmallerDegreePermutationRepresentation(NP), EP);
Print("E inside N': ", IsSubgroup(Nd, EP), "\n");
mx := Filtered(MaximalSubgroupClassReps(Nd), K -> Index(Nd, K) = 27);
H := mx[1];
nU := NaturalHomomorphismByNormalSubgroup(Nd, EP); U := Image(nU);
Spg := Image(IsomorphismPermGroup(Sp(4, 3))); Zs := Centre(Spg);
nS := NaturalHomomorphismByNormalSubgroup(Spg, Zs); US := Image(nS);
phi := IsomorphismGroups(U, US); Print("U4(2) ~ PSp4(3): ", phi <> fail, "\n");
zS := First(Elements(Zs), x -> Order(x) = 2);
zE := First(Elements(Centre(EP)), x -> Order(x) = 2);
DP := DirectProduct(H, Spg); e1 := Embedding(DP, 1); e2 := Embedding(DP, 2);
gens := List(GeneratorsOfGroup(H), h -> Image(e1, h) * Image(e2, PreImagesRepresentative(nS, Image(phi, Image(nU, h)))));
Add(gens, Image(e2, zS)); Add(gens, Image(e1, zE));
PH := Subgroup(DP, gens); Print("|fibre product| = ", Size(PH), "\n");
dz := Image(e1, zE) * Image(e2, zS);
qq := NaturalHomomorphismByNormalSubgroup(PH, Subgroup(PH, [dz])); Ht := Image(qq);
Ht := Image(SmallerDegreePermutationRepresentation(Ht));
tL := CharacterTable("2^(1+6)_-.2^4.A5");
for XX in [H, Ht] do
  tX := CharacterTable(XX); tr := TransformingPermutationsCharacterTables(tX, tL);
  Print("order ", Size(XX), " degree ", NrMovedPoints(XX), "  table iso with library: ", tr <> fail, "\n");
  if tr <> fail then PrintTo("/home/user/e-type/research/rank84-rank96/routeA/a6_e2_group.g", "GGENS := ", GeneratorsOfGroup(XX), ";\n"); fi;
od;
QUIT;
