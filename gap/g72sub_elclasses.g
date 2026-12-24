# representatives of the conjugacy classes of elements of L2(7) and SL2(25) as integer matrices, with for every
# subgroup class the list of element classes it meets (for scripts/g72sub_elements.py)
Read("/home/user/e-type/gap/g72sub_lib.g");
st := OutputTextFile(Concatenation(SCR, "elclasses.json"), false);; SetPrintFormattingStatus(st, false);;
J := function(x) return ReplacedString(String(x), " ", ""); end;;
Dump := function(name, pc, G) local cc, C, meets;
  cc := ConjugacyClasses(G); C := List(ConjugacyClassesSubgroups(G), Representative);
  meets := List(C, U -> Filtered([1 .. Length(cc)], i -> ForAny(Elements(U), x -> x in cc[i])));
  AppendTo(st, "\"", name, "\": {\"classes\": [", JoinStringsWithSeparator(List(cc, c -> Concatenation("{\"order\": ", String(Order(Representative(c))), ", \"size\": ", String(Size(c)),
     ", \"mat\": ", J(Image(pc.hom, Representative(c))), "}")), ","), "], \"subgroup_meets\": ", J(meets), "}");
end;;
AppendTo(st, "{"); Dump("L7", PB, L7); AppendTo(st, ",\n"); Dump("S25", PL, PL.P); AppendTo(st, "}\n"); CloseStream(st);
