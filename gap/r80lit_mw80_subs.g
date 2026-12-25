# Subgroup classes of SU2(41) = <B1, B2> (generators of the U2-action on MW80, scripts/r80lit_mw80_build.py).
# Input BG := [B1, B2] over GF(41^2) as a + 41 b = a + b*r, r^2 = 3 (3 is a non-residue mod 41).  Output OUT (JSON).
F := GF(41^2);; r := First(F, x -> x^2 = 3 * One(F));;
toF := function(n) return (n mod 41) * One(F) + (QuoInt(n, 41)) * r; end;;
mats := List(BG, B -> List(B, row -> List(row, toF)));;
G := Group(mats);; Print("order ", Size(G), "\n");
Fr := FreeGroup(2);; epi := GroupHomomorphismByImages(Fr, G, GeneratorsOfGroup(Fr), mats);;
nice := NiceMonomorphism(G);;
cc := ConjugacyClassesSubgroups(Image(nice));;
Print(Length(cc), " classes\n");
PrintTo(OUT, "[");
first := true;;
for c in cc do
  H := PreImage(nice, Representative(c));
  if Size(H) <= 2 or Size(H) >= Size(G) / 2 then continue; fi;
  words := List(SmallGeneratingSet(H), h -> LetterRepAssocWord(UnderlyingElement(PreImagesRepresentative(epi, h))));
  if not first then AppendTo(OUT, ","); fi; first := false;
  AppendTo(OUT, "{\"size\":", Size(H), ",\"name\":\"", StructureDescription(H), "\",\"words\":", words, "}\n");
od;
AppendTo(OUT, "]\n");
QUIT;
