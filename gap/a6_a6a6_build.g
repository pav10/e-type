# Route A, A6f: 2.(A6xA6).2^2 as the preimage in Spin(12) (Clifford algebra Cl(12) over F_17, half-spin 32) of the 6|6 partition
# stabiliser (A6xA6):2^2 < A12; table checked = library.  Writes routeA/a6_a6a6_group.g.
LoadPackage("ctbllib");
tL := CharacterTable("2.(A6xA6).2^2");
F := GF(17); o := One(F); i4 := 4 * o; r2 := 6 * o;
Xp := [[0,1],[1,0]] * o; Yi := [[0*o, -i4], [i4, 0*o]]; Zm := [[1,0],[0,-1]] * o; I2 := IdentityMat(2, F);
KP := function(L) local M, x; M := [[o]]; for x in L do M := KroneckerProduct(M, x); od; return M; end;
e := [];
for k in [1..6] do
  Add(e, KP(Concatenation(ListWithIdenticalEntries(k - 1, Zm), [Xp], ListWithIdenticalEntries(6 - k, I2))));
  Add(e, KP(Concatenation(ListWithIdenticalEntries(k - 1, Zm), [Yi], ListWithIdenticalEntries(6 - k, I2))));
od;
Print("Clifford relations: ", ForAll([1..12], a -> e[a]^2 = e[a]^0) and ForAll(Combinations([1..12], 2), c -> e[c[1]] * e[c[2]] = -e[c[2]] * e[c[1]]), "\n");
t := function(a, b) return (e[a] - e[b]) / r2; end;
Lift := function(perm)   # product of transposition lifts along a decomposition into transpositions
  local M, c, j;
  M := e[1]^0;
  for c in Cycles(perm, [1..12]) do for j in [Length(c), Length(c) - 1 .. 2] do M := M * t(c[1], c[j]); od; od;
  return M;
end;
# check: Lift is a projective representation of S12 on transpositions (sanity: (e_i - e_j)/r2 squares to 1)
om := Product(e);   # volume element; commutes with even elements
Print("omega^2 = ", om^2 = om^0 or om^2 = -om^0, "\n");
if om^2 = om^0 then lam := o; else lam := i4; fi;
omt := TransposedMat(om);
B := NullspaceMat(omt - lam * omt^0);          # row subspace, invariant under transposed even elements
Print("half-spin dim ", Length(B), "\n");
perms := [(1,2,3), (1,2,3,4,5,6)*(1,2), (7,8,9), (7,8,9,10,11,12)*(7,8), (1,2)(7,8), (1,7)(2,8)(3,9)(4,10)(5,11)(6,12)];
Print("even: ", List(perms, SignPerm), "\n");
gens := List(perms, p -> TransposedMat(Lift(p)));
half := List(gens, M -> List(B, r -> SolutionMat(B, r * M)));
Print("half-spin invariant: ", not fail in Flat(half), "\n");
Gm := Group(half); Print("|G| = ", Size(Gm), " target ", Size(tL), "\n");
iso := IsomorphismPermGroup(Gm); P := Image(iso); P := Image(SmallerDegreePermutationRepresentation(P));
Print("perm degree ", NrMovedPoints(P), "\n");
tP := CharacterTable(P); ok := TransformingPermutationsCharacterTables(tP, tL) <> fail;
Print("table iso with library: ", ok, "\n");
if ok then PrintTo("/home/user/e-type/research/rank84-rank96/routeA/a6_a6a6_group.g", "GGENS := ", GeneratorsOfGroup(P), ";\n"); fi;
QUIT;
