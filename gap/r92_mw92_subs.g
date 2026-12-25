# Subgroup classes of SU2(47) = <B1, B2> (the generators of the U2-action on MW92, scripts/r92_mw92_action.py), with
# generators as words in B1, B2 (PLAN 8.35).  Input: BG := [B1, B2] as lists over GF(47^2) given by [a, b] = a + b*i,
# i^2 = -1.  Output OUT (JSON): size, name, words.
F := GF(47^2);; i := First(F, x -> x^2 = -One(F));;
toF := function(n) return (n mod 47) * One(F) + (QuoInt(n, 47)) * i; end;;
mats := List(BG, B -> List(B, r -> List(r, toF)));;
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
