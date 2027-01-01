# Route A, A7: sharpen the glue-rank bound on a concrete group.  e_S = gcd(c_S, |Q| : Q <= K_S, Q without fixed vectors on V_rest)
# (sum over Q acts as |Q| on V_S and 0 on V_rest); t_p = min over p'-subgroups Q <= K_S of dim V_rest^Q.  Subgroups up to conjugacy;
# fixed dimensions from class distributions.
# usage: set GFILE, LIBNAME, TAG before reading.  Uses gen.txt candidates (S, d, c_S, [p,k,t]) and sharpens e_S and t_p.
LoadPackage("ctbllib"); Read("/home/user/e-type/gap/a3_cexp.g"); Read("/home/user/e-type/research/rank84-rank96/routeA/a7_lin_list.g");
Read(GFILE);
G := Group(GGENS); tG := CharacterTable(G); tL := CharacterTable(LIBNAME);
trn := TransformingPermutationsCharacterTables(tG, tL);
irr := Irr(tL); ccG := ConjugacyClasses(tG); ordL := OrdersClassRepresentatives(tL);
repL := List([1..Length(irr)], i -> Representative(ccG[i^(trn.columns^-1)]));   # library class i -> element of G
t0 := Runtime(); cls := ConjugacyClassesSubgroups(G); reps := List(cls, Representative);
Print(TAG, ": ", Length(reps), " subgroup classes (", Runtime() - t0, " ms)\n");
ccGl := List([1..Length(irr)], i -> ccG[i^(trn.columns^-1)]);     # G classes in library order
ClassOf := function(x) return PositionProperty(ccGl, C -> x in C); end;
dist := List(reps, function(Q) local v, c; v := List(irr, x -> 0); for c in ConjugacyClasses(Q) do v[ClassOf(Representative(c))] := v[ClassOf(Representative(c))] + Size(c); od; return v; end);
Print(TAG, ": class distributions done (", Runtime() - t0, " ms)\n");
ords := List(reps, Size);
gen := List(Filtered(SplitString(StringFile("/home/user/e-type/results/a7_glue_rank.txt"), "\n"), l -> l <> ""), l -> SplitString(l, "|"));
Orb := function(k) return Set(List(PrimeResidues(Conductor(irr[k])), j -> Position(irr, GaloisCyc(irr[k], j)))); end;
kcache := [];
OS := OutputTextFile(Concatenation("/home/user/e-type/results/a7_sub_", TAG, ".txt"), false); SetPrintFormattingStatus(OS, false);
for e in Filtered(LIN, x -> x[2] = LIBNAME) do
  groups := List(e[3], c -> [Orb(c[1]), c[2]]);
  row := First(gen, r -> r[1] = String(e[1]));
  out := EvalString(row[3]); newout := [];
  for cand in out do
    S := cand[1]; d := cand[2]; cS := cand[3];
    chR := Sum(Difference([1..Length(groups)], S), i -> groups[i][2] * Sum(groups[i][1], j -> irr[j]));
    KSl := Intersection(List(S, i -> Intersection(List(groups[i][1], j -> ClassPositionsOfKernel(irr[j])))));
    kc := First(kcache, x -> x[1] = KSl);
    if kc = fail then
      KS := NormalClosure(G, Group(Concatenation([One(G)], repL{KSl})));
      inK := List(reps, Q -> IsSubgroup(KS, Q));
      # subgroups are up to G-conjugacy and KS is normal, so the test is class-invariant
      kc := [KSl, inK]; Add(kcache, kc);
    fi;
    fix := List([1..Length(reps)], q -> dist[q] * ValuesOfClassFunction(chR) / ords[q]);
    good := Filtered([1..Length(reps)], q -> kc[2][q] and fix[q] = 0);
    eS := Gcd(Concatenation([cS], List(good, q -> ords[q])));
    res := [];
    for r in cand[4] do
      p := r[1]; kp := Valuation(eS, p); if kp = 0 then continue; fi;
      tq := Minimum(Concatenation([r[3]], List(Filtered([1..Length(reps)], q -> kc[2][q] and ords[q] mod p <> 0), q -> fix[q])));
      Add(res, [p, kp, tq]);
    od;
    Add(newout, [S, d, eS, res]);
  od;
  AppendTo(OS, e[1], "|", e[2], "|", newout, "\n");
od;
CloseStream(OS);
QUIT;
