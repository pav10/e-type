# Generalised A7 glue-rank bound: for every union S of rational constituents (proper, nonempty) record d = dim V_S, the central glue
# exponent c_S (gap/a3_cexp.g) and for p | c_S: t_p = bound on the K_S-trivial composition length of V_rest mod p, K_S = ker V_S
# (Brauer table if available; else min over p'-elements z in K_S of dim Fix(z) on V_rest).
LoadPackage("ctbllib"); Read("/home/user/e-type/gap/a3_cexp.g");
if not IsBound(INF) then INF := "/tmp/claude-0/s/163932664219/scratchpad/a10/gr_in.g"; fi; Read(INF);
OS := OutputTextFile(OUTF, false); SetPrintFormattingStatus(OS, false);
Orb := function(irr, k) return Set(List(PrimeResidues(Conductor(irr[k])), j -> Position(irr, GaloisCyc(irr[k], j)))); end;
names := []; tabs := []; btabs := [];
for e in GRIN do
  k := Position(names, e[2]);
  if k = fail then Add(names, e[2]); Add(tabs, CharacterTable(e[2])); k := Length(names);
    Add(btabs, List(Set(Factors(Size(tabs[k]))), p -> [p, tabs[k] mod p])); fi;
  t := tabs[k]; irr := Irr(t); ord := OrdersClassRepresentatives(t);
  groups := List(e[3], c -> [Orb(irr, c[1]), c[2]]);
  cons := Concatenation(List(groups, g -> g[1]));
  Dd := GlueSetup(t, cons);
  out := [];
  for S in Filtered(Combinations([1..Length(groups)]), x -> x <> [] and Length(x) < Length(groups)) do
    mask := Concatenation(List([1..Length(groups)], i -> List(groups[i][1], j -> i in S)));
    cS := GlueExpS(Dd, mask);
    if cS = fail then continue; fi;
    chS := Sum(S, i -> groups[i][2] * Sum(groups[i][1], j -> irr[j]));
    chR := Sum(Difference([1..Length(groups)], S), i -> groups[i][2] * Sum(groups[i][1], j -> irr[j]));
    d := chS[1];
    KS := Intersection(List(S, i -> Intersection(List(groups[i][1], j -> ClassPositionsOfKernel(irr[j])))));
    res := [];
    for pb in btabs[k] do
      p := pb[1]; kp := Valuation(cS, p);
      if kp = 0 then continue; fi;
      tq := Minimum(List(Filtered(KS, i -> ord[i] mod p <> 0), i -> Sum([0..ord[i]-1], j -> chR[PowerMap(t, j, i)]) / ord[i]));
      if pb[2] <> fail then
        bt := pb[2]; reg := GetFusionMap(bt, t); Kreg := Filtered([1..Length(reg)], i -> reg[i] in KS);
        triv := Filtered([1..Length(Irr(bt))], j -> ForAll(Kreg, i -> Irr(bt)[j][i] = Irr(bt)[j][1]));
        dec := Decomposition(Irr(bt), [chR{reg}], "nonnegative")[1];
        if dec <> fail then tq := Minimum(tq, Sum(triv, j -> dec[j] * Irr(bt)[j][1])); fi;
      fi;
      Add(res, [p, kp, tq]);
    od;
    Add(out, [S, d, cS, res]);
  od;
  AppendTo(OS, e[1], "|", e[2], "|", out, "\n");
od;
CloseStream(OS); QUIT;
