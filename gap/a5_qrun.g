LoadPackage("ctbllib");
Read("/home/user/e-type/gap/a5_mod5.g");
OS := OutputTextFile("/tmp/claude-0/s/163932664219/scratchpad/a3/q5.txt", false); SetPrintFormattingStatus(OS, false);
Read("research/rank84-rank96/routeA/a5_surv.g");
for i in [1..Length(SURV)] do
  t := CharacterTable(SURV[i][1]); irr := Irr(t); chi := 0 * irr[1];
  for c in SURV[i][2] do
    cd := Conductor(ValuesOfClassFunction(irr[c[1]]));
    mates := Set(Filtered([1..cd], k -> Gcd(k, cd) = 1), k -> List(ValuesOfClassFunction(irr[c[1]]), y -> GaloisCyc(y, k)));
    chi := chi + c[2] * Sum(Filtered(irr, y -> ValuesOfClassFunction(y) in mates));
  od;
  r := QTest(t, chi);
  AppendTo(OS, "Q5|", i, "|", SURV[i][1], "|", r[1], "|", r[2], "\n");
od;
CloseStream(OS); QUIT;
