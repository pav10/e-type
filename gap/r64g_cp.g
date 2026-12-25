# r64g: G-lattices of rank 64 for central products X o Y (X, Y quasisimple with centre 2), from permutation modules
# (gap/glattice2.g BuildLattice).  Driver variables: WHICH in ["17_5", "17_6", "6_6", "5_6"]; output in agentR/lat.
Read("/home/user/e-type/gap/glattice2.g");
OUTD := "/tmp/claude-0/s/163932664219/scratchpad/agentR/lat/";
CProd64 := function(A, B)
  local P, D, z, e1, e2, hom;
  A := PermRep(A); B := PermRep(B);
  D := DirectProduct(A, B);
  e1 := Embedding(D, 1); e2 := Embedding(D, 2);
  z := Image(e1, First(Centre(A), x -> Order(x) = 2)) * Image(e2, First(Centre(B), x -> Order(x) = 2));
  hom := NaturalHomomorphismByNormalSubgroup(D, Subgroup(D, [z]));
  P := Image(hom);
  P := Image(SmallerDegreePermutationRepresentation(P));
  return P;
end;
if WHICH = "17_5" then G := CProd64(SL(2, 17), SL(2, 5));
elif WHICH = "17_6" then G := CProd64(SL(2, 17), SL(2, 9));
elif WHICH = "6_6" then G := CProd64(SL(2, 9), SL(2, 9));
elif WHICH = "5_6" then G := CProd64(SL(2, 5), SL(2, 9));
fi;
Print("# ", WHICH, " order ", Size(G), " degree ", NrMovedPoints(G), "\n");
tbl := CharacterTable(G);; irr := Irr(tbl);;
Print("# faithful-free irreducible degrees with field degrees: ",
  Collected(List(Filtered(irr, c -> Size(KernelOfCharacter(c)) = 1), c -> [c[1], Dimension(Field(Rationals, ValuesOfClassFunction(c))), Indicator(tbl, [c], 2)[1]])), "\n");
for job in JOBS do   # [d, e, pick, tag]
  BuildLattice(G, job[1], job[2], job[3], Concatenation(OUTD, WHICH, "_", job[4], ".json"));
od;
QUIT;
