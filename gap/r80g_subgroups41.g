# (r80g: copy of gap/r92_subgroups.g for PSL2(41) and its degree-40 characters.)
# Conjugacy classes of subgroups H of PSL2(47) (generators = GeneratorsOfGroup(PSL(2,47)), as in gap/r92_induce.g),
# with generators of H as words in those generators and the multiplicities <chi|_H, 1> of the 46-dimensional characters
# (= ranks of fixed sublattices).  PLAN 8.35.   Output OUT (JSON).
G := PSL(2, 41);;
gens := GeneratorsOfGroup(G);;
F := FreeGroup(2);; epi := GroupHomomorphismByImages(F, G, GeneratorsOfGroup(F), gens);;
tbl := CharacterTable(G);; irr := Irr(tbl);;
cc := ConjugacyClassesSubgroups(G);;
Print(Length(cc), " classes of subgroups\n");
PrintTo(OUT, "[");
first := true;;
for c in cc do
  H := Representative(c);
  if Size(H) = 1 or Size(H) = Size(G) then continue; fi;
  hg := SmallGeneratingSet(H);
  words := List(hg, h -> LetterRepAssocWord(UnderlyingElement(PreImagesRepresentative(epi, h))));
  mult := List(Filtered([1..Length(irr)], i -> irr[i][1] = 40),
               i -> [i, Conductor(irr[i]), irr[i][1], ScalarProduct(RestrictedClassFunction(irr[i], H), TrivialCharacter(H))]);
  if not first then AppendTo(OUT, ","); fi; first := false;
  AppendTo(OUT, "{\"size\":", Size(H), ",\"name\":\"", StructureDescription(H), "\",\"words\":", words, ",\"mult\":", mult, "}\n");
od;
AppendTo(OUT, "]\n");
QUIT;
