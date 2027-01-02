# Joint 5-adic split data on subgroups H <= G with 5 not dividing |H| (Maxes / fusion sources to depth DEPTH, normal subgroups of G).
# For chi|_H: H-rational constituents (Galois orbits) with multiplicities, F_5-composition parts, and for every proper union S
# (at most MAXC constituents): d, c_S (class sums of H), glue-rank res.  Line: SJ|id|path|parts|[[S,d,c,res],...]
LoadPackage("ctbllib"); Read("/home/user/e-type/gap/a3_cexp.g"); Read(INF);
if not IsBound(DEPTH) then DEPTH := 2; fi; if not IsBound(MAXC) then MAXC := 10; fi;
OS := OutputTextFile(OUTF, false); SetPrintFormattingStatus(OS, false);
Orb := function(irr, k) return Set(List(PrimeResidues(Conductor(irr[k])), j -> Position(irr, GaloisCyc(irr[k], j)))); end;
orbsum := function(t, i) local irr; irr := Irr(t); return Sum(irr{Orb(irr, i)}); end;
DoH := function(id, path, tH, chiH)
  local irr, mult, idx, groups, i, o, parts, seen, F, bt, cons, Dd, out, S, mask, cS, chS, chR, d, KS, res, p, kp, tq, ord, reg, Kreg, triv, dec, gi;
  irr := Irr(tH); ord := OrdersClassRepresentatives(tH);
  mult := List(irr, x -> ScalarProduct(tH, x, chiH));
  idx := Filtered([1..Length(irr)], i -> mult[i] <> 0); groups := [];
  while idx <> [] do o := Orb(irr, idx[1]); Add(groups, [o, mult[idx[1]]]); idx := Difference(idx, o); od;
  if Length(groups) > MAXC then return; fi;
  parts := [];
  for gi in [1..Length(groups)] do
    seen := [];
    for i in groups[gi][1] do
      if i in seen then continue; fi;
      F := Set(List([0..Conductor(irr[i])], j -> Position(irr, GaloisCyc(irr[i], 5^j))));
      UniteSet(seen, F); Add(parts, [gi, irr[i][1] * Length(F), groups[gi][2]]);   # over F_5: mult copies of each Frobenius orbit sum
    od;
  od;
  cons := Concatenation(List(groups, g -> g[1])); out := [];
  if Length(groups) > 1 then
    Dd := GlueSetup(tH, cons);
    for S in Filtered(Combinations([1..Length(groups)]), x -> x <> [] and Length(x) < Length(groups)) do
      mask := Concatenation(List([1..Length(groups)], i -> List(groups[i][1], j -> i in S)));
      cS := GlueExpS(Dd, mask); if cS = fail then continue; fi;
      chS := Sum(S, i -> groups[i][2] * Sum(groups[i][1], j -> irr[j]));
      chR := Sum(Difference([1..Length(groups)], S), i -> groups[i][2] * Sum(groups[i][1], j -> irr[j]));
      d := chS[1]; KS := Intersection(List(S, i -> Intersection(List(groups[i][1], j -> ClassPositionsOfKernel(irr[j])))));
      res := [];
      for p in Set(Factors(Size(tH))) do
        kp := Valuation(cS, p); if kp = 0 then continue; fi;
        tq := Minimum(List(Filtered(KS, i -> ord[i] mod p <> 0), i -> Sum([0..ord[i]-1], j -> chR[PowerMap(tH, j, i)]) / ord[i]));
        Add(res, [p, kp, tq]);
      od;
      Add(out, [S, d, cS, res]);
    od;
  fi;
  AppendTo(OS, "SJ|", id, "|", path, "|", parts, "|", out, "\n");
end;
Walk := function(id, path, tH, chiH, depth)
  local subs, nm, tM, fus;
  if Size(tH) mod 5 <> 0 then DoH(id, path, tH, chiH); fi;
  if depth >= DEPTH then return; fi;
  subs := [];
  if HasMaxes(tH) then subs := ShallowCopy(Maxes(tH)); fi;
  for nm in NamesOfFusionSources(tH) do if not nm in subs then Add(subs, nm); fi; od;
  for nm in subs do
    tM := CharacterTable(nm);
    if tM = fail or Size(tM) >= Size(tH) or Size(tH) mod Size(tM) <> 0 then continue; fi;
    fus := GetFusionMap(tM, tH);
    if fus = fail or Length(fus) <> NrConjugacyClasses(tM) then continue; fi;
    Walk(id, Concatenation(path, "/", nm), tM, ClassFunction(tM, chiH{fus}), depth + 1);
  od;
end;
TB := rec(); NS := rec();
for e in GRIN do
  t := CharacterTable(e[2]);
  chi := ClassFunction(t, Sum(e[3], c -> c[2] * orbsum(t, c[1])));
  Walk(e[1], "", t, chi, 0);
  for N in ClassPositionsOfNormalSubgroups(t) do
    if Length(N) = NrConjugacyClasses(t) or Length(N) = 1 then continue; fi;
    if Sum(SizesConjugacyClasses(t){N}) mod 5 = 0 then continue; fi;
    tn := CharacterTableOfNormalSubgroup(t, N);
    if tn = fail or Length(Irr(tn)) <> NrConjugacyClasses(tn) then continue; fi;
    fus := GetFusionMap(tn, t);
    DoH(e[1], Concatenation("N", String(Size(t) / Size(tn))), tn, ClassFunction(tn, chi{fus}));
  od;
  AppendTo(OS, "END|", e[1], "\n");
od;
CloseStream(OS); QUIT;
