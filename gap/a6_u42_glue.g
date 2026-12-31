# Route A, A6d: (3xU4(2)):2 survivors, lattices + Brauer layers of D_p (p = 2, 3) for 10-13, 15, 16, with twists applied
# After the run: gzip routeA/a6_u42g_lattices.jsonl
# explicitly and composition factors identified with library Brauer characters.
LoadPackage("ctbllib");
Read("/home/user/e-type/gap/a6_lattice_graph.g");
L := SimpleLieAlgebra("E", 6, Rationals); R := RootSystem(L); W := WeylGroup(R);
orb27 := Orbit(W, [1,0,0,0,0,0], OnRight);
hom := ActionHomomorphism(W, orb27, OnRight); p27 := Image(hom);
S3 := SymmetricGroup(3); D := DirectProduct(S3, p27); e1 := Embedding(D, 1); e2 := Embedding(D, 2);
G := Group(Concatenation(List(GeneratorsOfGroup(DerivedSubgroup(W)), g -> Image(e2, Image(hom, g))),
   [Image(e1, (1,2,3)), Image(e1, (1,2)) * Image(e2, Image(hom, GeneratorsOfGroup(W)[1]))]));
tG := CharacterTable(G); tL := CharacterTable("(3xU4(2)):2");
tr := TransformingPermutationsCharacterTables(tG, tL);
cc := ConjugacyClasses(tG);
LibOnG := k -> Permuted(ValuesOfClassFunction(Irr(tL)[k]), tr.columns^-1);
Print("check: ", ForAll([1..NrConjugacyClasses(tL)], k -> LibOnG(k) in List(Irr(tG), ValuesOfClassFunction)), "\n");
Print("degrees 15..24: ", List([15..24], k -> Irr(tL)[k][1]), "\n");
Read("/home/user/e-type/gap/a3_cexp.g");
cc := ConjugacyClasses(tG);
LibOnG := k -> Permuted(ValuesOfClassFunction(Irr(tL)[k]), tr.columns^-1);
Print("check: ", ForAll([1..NrConjugacyClasses(tL)], k -> LibOnG(k) in List(Irr(tG), ValuesOfClassFunction)), "\n");
Print("degrees 15..24: ", List([15..24], k -> Irr(tL)[k][1]), "\n");
Read("/home/user/e-type/gap/a3_cexp.g");
cc := ConjugacyClasses(tG); pts := [1..30];
osets := Concatenation(Orbits(G, pts), Orbits(G, Cartesian(pts, pts), OnTuples));
osets := Concatenation(osets, Filtered(Orbits(G, Cartesian(pts, pts, pts), OnTuples), O -> Length(O) <= 1500));
Act := function(x, g) if IsList(x) then return OnTuples(x, g); else return x^g; fi; end;
pcs := List(osets, O -> PermutationCharacter(G, O, Act));
lin := Filtered([1..NrConjugacyClasses(tL)], k -> Irr(tL)[k][1] = 1);
gensG := GeneratorsOfGroup(G);
ClassPos := g -> PositionProperty(cc, c -> g in c);
genCls := List(gensG, ClassPos);
# library Brauer characters, as functions on G-classes:  value at G-class m = libvalue[m^tr.columns]
BR := rec();
for p in [2, 3] do
  b := tL mod p; fus := GetFusionMap(b, tL);
  BR.(String(p)) := rec(tab := b, fus := fus, irr := Irr(b));
od;
reps := List(cc, Representative);
IdentifyFactor := function(f, p)   # f: MTX module over GF(p) on generators gensG; returns its Brauer character as a list of library indices
  local mats, hom, b, pr, v, js, dec, sol;
  mats := MTX.Generators(f);
  hom := GroupHomomorphismByImages(G, Group(mats), gensG, mats);
  if hom = fail then mats := List(mats, TransposedMat); hom := GroupHomomorphismByImages(G, Group(mats), gensG, mats); fi;
  if hom = fail then Error("module matrices are neither a representation nor an anti-representation"); fi;
  b := BR.(String(p));
  pr := Filtered([1..Length(cc)], m -> Order(reps[m]) mod p <> 0);
  v := List(pr, m -> BrauerCharacterValue(Image(hom, reps[m])));
  js := List(pr, m -> Position(b.fus, m^tr.columns));
  if fail in js or fail in v then Error("class correspondence"); fi;
  dec := List(b.irr, x -> x{js});
  sol := SolutionMat(dec, v);
  if sol = fail or not ForAll(sol, x -> IsInt(x) and x >= 0) then Error("Brauer decomposition ", sol); fi;
  return Concatenation(List([1..Length(sol)], i -> ListWithIdenticalEntries(sol[i], i)));
end;
SumLat := function(A, B) local d, M; M := Concatenation(A, B); d := Lcm(List(Flat(M), DenominatorRat));
  return Filtered(HermiteNormalFormIntegerMat(d * M), x -> not IsZero(x)) / d; end;
QuotFactors := function(XX, YY, mats, p)
  local Xi, loc, M, sub, S, Q, F;
  F := GF(p); Xi := XX^-1; loc := List(mats, m -> XX * m * Xi);
  M := GModuleByMats(List(loc, x -> x * One(F)), F);
  sub := List(YY * Xi, r -> r * One(F));
  if RankMat(sub) = Length(XX) then return []; fi;
  S := MTX.SubGModule(M, sub);
  if Length(S) = 0 then Q := M; else Q := MTX.InducedActionFactorModule(M, S); fi;
  return SortedList(Concatenation(List(MTX.CompositionFactors(Q), f -> IdentifyFactor(f, p))));
end;
LayersD := function(A, mats, p)   # Brauer factors of D = L^#/L (p-part), L = Z^d with Gram A
  local d, Id, Ld, out, k, X, Y;
  d := Length(A); Id := IdentityMat(d); Ld := A^-1; out := [];
  k := 0;
  repeat
    X := SumLat(Id, p^k * Ld); Y := SumLat(Id, p^(k+1) * Ld);
    if X = Id then break; fi;
    Append(out, QuotFactors(X, Y, mats, p)); k := k + 1;
  until k > 6;
  return SortedList(out);
end;
vv := function(M, p) return Minimum(List(Filtered(Flat(M), x -> x <> 0), x -> Valuation(NumeratorRat(x), p) - Valuation(DenominatorRat(x), p))); end;
OS := OutputTextFile("/home/user/e-type/research/rank84-rank96/routeA/a6_u42g_lattices.jsonl", false); SetPrintFormattingStatus(OS, false);
OL := OutputTextFile("/home/user/e-type/research/rank84-rank96/routeA/a6_u42g_layers.txt", false); SetPrintFormattingStatus(OL, false);
DoModule := function(k, md)
  local locs, globs, P, j, N, FN, Mn, p, v, cexp;
  cexp := rec(("2") := 3, ("3") := 2);
  # sanity: reduction factors of the module itself
  for p in [2, 3] do
    Print("   ", k, " mod ", p, ": ", QuotFactors(IdentityMat(md.dim), p * IdentityMat(md.dim), md.mats, p), "\n");
  od;
  locs := List([2, 3, 5], q -> PleskenLocal(md.mats, q)); globs := GlobalLattices(locs);
  P := Set(Concatenation([2,3,5], Set(Factors(AbsInt(DeterminantMat(md.F))))));
  LGExport2(OS, Concatenation("u42_", String(k)), md, globs, P);
  for j in [1..Length(globs)] do
    N := globs[j]; FN := N * md.F * TransposedMat(N); Mn := List(md.mats, x -> N * x * N^-1);
    for p in [2, 3] do
      for v in [-vv(FN, p)..cexp.(String(p)) + vv(FN^-1, p)] do
        AppendTo(OL, k, "|", j - 1, "|", p, "|", v, "|", FN[1][1], "|", LayersD(p^v * FN, Mn, p), "\n");
      od;
    od;
  od;
  Print(k, ": ", Length(globs), " lattices\n");
end;
Twist := function(md, l) local s; s := List(genCls, i -> LibOnG(l)[i]);
  return rec(B := md.B, F := md.F, dim := md.dim, mats := List([1..Length(md.mats)], i -> s[i] * md.mats[i])); end;
DONE := [];
MakeAct := function(hom) return function(x, g) return x^Image(hom, g); end; end;
for k in [10, 12] do
  found := fail;
  for kb in Set(List(lin, l -> Position(Irr(tL), Irr(tL)[k] * Irr(tL)[l]))) do
    for i in [1..Length(osets)] do
      if found = fail and ScalarProduct(tG, ClassFunction(tG, LibOnG(kb)), pcs[i]) = 1 then found := [kb, i]; fi;
    od;
  od;
  md := LGModule(G, cc, LibOnG(found[1]), osets[found[2]], Act);
  for l in lin do
    k2 := Position(Irr(tL), Irr(tL)[found[1]] * Irr(tL)[l]);
    if k2 in [10, 11, 12, 13] and not k2 in DONE then DoModule(k2, Twist(md, l)); Add(DONE, k2); fi;
  od;
od;
mx := MaximalSubgroupClassReps(G);
for K in Filtered(mx, K -> Index(G, K) = 40) do
  for K2 in MaximalSubgroupClassReps(K) do
    if Index(G, K2) <> 120 then continue; fi;
    pc := PermutationCharacter(G, K2);
    for k in [15, 16] do
      if ScalarProduct(tG, ClassFunction(tG, LibOnG(k)), pc) = 1 and not k in DONE then
        hom := FactorCosetAction(G, K2);
        md := LGModule(G, cc, LibOnG(k), [1..120], MakeAct(hom));
        DoModule(k, md); Add(DONE, k);
      fi;
    od;
  od;
od;
CloseStream(OS); CloseStream(OL); QUIT;
