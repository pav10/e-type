# Route A, A5a: the Z-span of 2.U4(2) (derived group of the centraliser of omega = cox^10 in W(E8)) acting on the E8 root lattice
# equals End_{Z[omega]}(E8) (index 1).  Hence the faithful rational 8 of 2.U4(2) is "globally irreducible" in the sense of Theorem M
# (gap/a5_iso.g): every 2.U4(2)-lattice in an isotypic sum of it is E8 tensor_{Z[omega]} N.
L := SimpleLieAlgebra("E", 8, Rationals); R := RootSystem(L); W := WeylGroup(R);
Print("|W| = ", Size(W), "\n");
G := CartanMatrix(R);          # Gram of E8 root lattice in the simple-root basis
# the Weyl group acts on the root lattice in the simple-root basis (row vectors): check invariance
Print(ForAll(GeneratorsOfGroup(W), g -> g * G * TransposedMat(g) = G), ForAll(GeneratorsOfGroup(W), g -> TransposedMat(g) * G * g = G), ForAll(GeneratorsOfGroup(W), g -> g * G^-1 * TransposedMat(g) = G^-1), "\n");
cox := Product(GeneratorsOfGroup(W)); Print("Coxeter order ", Order(cox), "\n");
w := cox^10; Assert(0, Order(w) = 3 and RankMat(w - w^0) = 8); Print("fpf order 3 found\n");
C := Centralizer(W, w); Print("|C| = ", Size(C), "\n");
D := DerivedSubgroup(C); Print("|D| = ", Size(D), "  structure ", StructureDescription(D: short), "\n");
# Z-span of the elements of a group as 8x8 integer matrices
ZSpan := function(H)
  local gens, rows, B, new, x, y, M;
  rows := [Flat(One(H))]; B := HermiteNormalFormIntegerMat(rows);
  gens := GeneratorsOfGroup(H);
  repeat
    new := false;
    for x in ShallowCopy(B) do
      for y in gens do
        M := Flat(List([1..8], i -> x{[8*(i-1)+1..8*i]}) * y);
        if SolutionIntMat(B, M) = fail then B := HermiteNormalFormIntegerMat(Concatenation(B, [M])); new := true; fi;
      od;
    od;
  until not new;
  return Filtered(B, r -> not IsZero(r));
end;
LD := ZSpan(D); Print("rank Z-span(2.U4(2)) = ", Length(LD), "\n");
LC := ZSpan(C); Print("rank Z-span(3x2.U4(2)) = ", Length(LC), "\n");
# E = End_O(X), O = Z[w]: the commutant of w in M_8(Z)
Ecomm := NullspaceIntMat(List(IdentityMat(64), v -> Flat(List([1..8], i -> v{[8*(i-1)+1..8*i]}) * w - w * List([1..8], i -> v{[8*(i-1)+1..8*i]}))));
Ecomm := HermiteNormalFormIntegerMat(List(Ecomm, Flat)); Print("rank End_O = ", Length(Ecomm), "\n");
idx := function(sub, sup) local S; S := List(sub, r -> SolutionIntMat(sup, r)); return AbsInt(DeterminantMat(S)); end;
Print("[End_O : Zspan(2.U4(2))] = ", Collected(Factors(idx(LD, Ecomm))), "\n");
Print("[End_O : Zspan(3x2.U4(2))] = ", Collected(Factors(Maximum(1,idx(LC, Ecomm)))), "\n");
# exponent: smallest c with c*End_O in span
ex := function(sub, sup) local c, ok; for c in [1..10000] do if ForAll(sup, r -> SolutionIntMat(sub, c*r) <> fail) then return c; fi; od; return fail; end;
Print("exponent c for 2.U4(2): ", ex(LD, Ecomm), "\n");
Print("exponent c for 3x2.U4(2): ", ex(LC, Ecomm), "\n");
QUIT;
