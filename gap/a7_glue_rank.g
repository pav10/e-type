# Route A, A7: glue-rank bound for characters with linear constituents.  For each candidate sub-representation V_S (subsets of the
# linear constituents; single constituents with nontrivial kernel) record d = dim V_S, the central glue exponent c_S and, for p | c_S,
# t_p = bound on the K_S-trivial composition length of V_rest mod p (Brauer table if available; else min over p'-elements z in K_S of
# the fixed dimension of z on V_rest).  Then min L min L^# <= gamma_d^2 prod_p p^(2 v_p(c_S) min(t_p, d) / d).
LoadPackage("ctbllib"); Read("/home/user/e-type/gap/a3_cexp.g"); Read("/home/user/e-type/research/rank84-rank96/routeA/a7_lin_list.g");
names := []; tabs := []; btabs := [];
OS := OutputTextFile("/home/user/e-type/results/a7_glue_rank.txt", false); SetPrintFormattingStatus(OS, false);
Orb := function(irr, k) return Set(List(PrimeResidues(Conductor(irr[k])), j -> Position(irr, GaloisCyc(irr[k], j)))); end;
for e in LIN do
  k := Position(names, e[2]);
  if k = fail then Add(names, e[2]); Add(tabs, CharacterTable(e[2])); k := Length(names);
    Add(btabs, List(Set(Factors(Size(tabs[k]))), p -> [p, tabs[k] mod p])); fi;
  t := tabs[k]; irr := Irr(t); ord := OrdersClassRepresentatives(t); nc := Length(ord);
  groups := List(e[3], c -> [Orb(irr, c[1]), c[2]]);       # rational constituents
  cons := Concatenation(List(groups, g -> g[1]));
  Dd := GlueSetup(t, cons);
  linidx := Filtered([1..Length(groups)], i -> irr[groups[i][1][1]][1] = 1);
  cand := Combinations(linidx); cand := Filtered(cand, x -> x <> []);
  Append(cand, List(Filtered([1..Length(groups)], i -> not i in linidx and Length(ClassPositionsOfKernel(irr[groups[i][1][1]])) > 1), i -> [i]));
  out := [];
  for S in cand do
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
QUIT;
