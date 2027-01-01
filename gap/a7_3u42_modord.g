# ORDER (sum of valuations) version: for each irreducible chi_k of (3xU4(2)):2 and p in {2,3,5}: max over G-invariant Z_p-lattices N in chi_k of the p-exponent of
# (N (x) Q_p/Z_p)^T for the tests T: 1 = G-fixed, 2 = sign-eigen (g x = lambda2(g) x), 3 = ker(chi2)-fixed, 4 = ker(chi3)=U4(2)-fixed,
# 5 = ker(chi4)=3-fixed.  -1 means W^T <> 0.
LoadPackage("ctbllib"); Read("/home/user/e-type/gap/a6_lattice_graph.g");
Read("/home/user/e-type/research/rank84-rank96/routeA/a7_group_3u42.g");
G := Group(GGENS); tG := CharacterTable(G); tL := CharacterTable("(3xU4(2)):2"); irr := Irr(tL);
trn := TransformingPermutationsCharacterTables(tG, tL);
ccG := ConjugacyClasses(tG); ccL := List([1..Length(irr)], i -> ccG[i^(trn.columns^-1)]);
OnG := k -> Permuted(ValuesOfClassFunction(irr[k]), trn.columns^-1);   # values in G's class order
Ker := k -> NormalClosure(G, Group(Concatenation([One(G)], List(ClassPositionsOfKernel(irr[k]), i -> Representative(ccL[i])))));
K2 := Ker(2); K3 := Ker(3); K4 := Ker(4); Print("kernel sizes ", List([K2, K3, K4], Size), "\n");
subs := List(ConjugacyClassesSubgroups(G), Representative);
subs := Filtered(subs, U -> Index(G, U) <= 4000); SortBy(subs, U -> Index(G, U));
ClassOf := function(x) return PositionProperty(ccL, C -> x in C); end;
dist := List(subs, function(Q) local v, c; v := List(irr, x -> 0); for c in ConjugacyClasses(Q) do v[ClassOf(Representative(c))] := v[ClassOf(Representative(c))] + Size(c); od; return v; end);
pExp := function(C, p) local ed; ed := ElementaryDivisorsMat(C); if Number(ed, x -> x <> 0) < Length(C) then return -1; fi; return Sum(List(Filtered(ed, x -> x <> 0), x -> Valuation(x, p))); end;
OS := OutputTextFile("/home/user/e-type/results/a7_3u42_modord.txt", false); SetPrintFormattingStatus(OS, false);
for k in [1..20] do
  q := First([1..Length(subs)], q -> dist[q] * ValuesOfClassFunction(irr[k]) / Size(subs[q]) = 1);
  U := subs[q]; hom := FactorCosetAction(G, U); n := Index(G, U);
  md := LGModule(G, ConjugacyClasses(tG), OnG(k), [1..n], function(x, g) return x^Image(hom, g); end);
  Print("chi", k, " index ", n, " dim ", md.dim, "\n");
  if md.dim <> irr[k][1] then Error("dim"); fi;
  mh := GroupHomomorphismByImagesNC(G, Group(md.mats), GGENS, md.mats);
  lam := List(GGENS, g -> irr[2][ClassOf(g)]);
  tests := [List(md.mats, m -> m - m^0), List([1..Length(GGENS)], i -> md.mats[i] - lam[i] * md.mats[i]^0)];
  for K in [K2, K3, K4] do Add(tests, List(GeneratorsOfGroup(K), g -> Image(mh, g) - md.mats[1]^0)); od;
  for p in [2, 3, 5] do
    locs := PleskenLocal(md.mats, p);
    res := List([1..5], i -> 0);
    for N in locs do
      Ni := N^-1;
      for i in [1..5] do
        e := pExp(TransposedMat(Concatenation(List(tests[i], D -> TransposedMat(N * D * Ni)))), p);
        if e = -1 or res[i] = -1 then res[i] := -1; else res[i] := Maximum(res[i], e); fi;
      od;
    od;
    Print("   p=", p, " lattices ", Length(locs), " exps ", res, "\n");
    AppendTo(OS, k, "|", p, "|", Length(locs), "|", res, "\n");
  od;
od;
QUIT;
