# generators (6x6 and 24x24 integer matrices) of the subgroup class representatives, for scripts/g72sub_fixed.py
Read("/home/user/e-type/gap/g72sub_lib.g");
C1 := List(ConjugacyClassesSubgroups(L7), Representative);; C2 := List(ConjugacyClassesSubgroups(PL.P), Representative);;
st := OutputTextFile(Concatenation(SCR, "classgens.json"), false);; SetPrintFormattingStatus(st, false);;
J := function(x) return ReplacedString(String(x), " ", ""); end;;
AppendTo(st, "{\"L7\": [", JoinStringsWithSeparator(List(C1, U -> Concatenation("{\"order\": ", String(Size(U)), ", \"gens\": ", J(MatsOf(PB, U)), "}")), ","), "],\n");
AppendTo(st, "\"S25\": [", JoinStringsWithSeparator(List(C2, U -> Concatenation("{\"order\": ", String(Size(U)), ", \"gens\": ", J(MatsOf(PL, U)), "}")), ","), "]}\n");
CloseStream(st);
