# Route A, A6c driver: module-level 5-adic gluing test on the 10 D10 characters left by the factor-level test.
Read("/home/user/e-type/gap/a6_d10_mod5.g");
Read("/home/user/e-type/research/rank84-rank96/routeA/a6_d10_left10.g");
LATS := rec(); CD := rec();
Lats := function(k) if not IsBound(LATS.(String(k))) then LATS.(String(k)) := LatsFor(k); fi; return LATS.(String(k)); end;
Pairs := function(k, c) local e, out, a, L, lam;
  e := First(ADM5, x -> x[1] = k and x[2] = c); out := [];
  for a in e[3] do
    L := Filtered(Lats(k), x -> x.FN = a[1]);
    if Length(L) <> 1 then Error("FN match not unique for ", k); fi;
    for lam in a[2] do Add(out, [L[1], lam]); od;
  od;
  return out; end;
OS := OutputTextFile("/home/user/e-type/results/a6_d10_mod5.txt", false); SetPrintFormattingStatus(OS, false);
for ch in LEFT10 do
  comps := ch[2];
  hub := PositionProperty(comps, x -> x[1] = 107);
  comps := Concatenation([comps[hub]], comps{Difference([1..Length(comps)], [hub])});
  P := List(comps, x -> Pairs(x[1], x[2]));
  data := List([1..Length(comps)], i -> List(P[i], pr -> CompData(comps[i][1], pr[1], pr[2])));
  ntup := 0; nglue := 0; wit := fail;
  for t in Cartesian(List(data, d -> [1..Length(d)])) do
    ntup := ntup + 1;
    res := GlueTest(List([1..Length(t)], i -> data[i][t[i]]), 32);
    if res <> fail then nglue := nglue + 1; if wit = fail then wit := [List([1..Length(t)], i -> data[i][t[i]].lam), res.tries]; fi; fi;
  od;
  Print(ch[1], " ", List(comps, x -> x[1]), ": tuples ", ntup, ", glueable ", nglue, " ", wit, "\n");
  Print("   stats ", GLUESTAT, "\n"); GLUESTAT := rec();
  AppendTo(OS, ch[1], "|", List(comps, x -> x[1]), "|", ntup, "|", nglue, "|", wit, "\n");
od;
CloseStream(OS); QUIT;
