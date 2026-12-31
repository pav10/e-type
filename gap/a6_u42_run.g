# Route A, A6: lattice-graph bound for the 48 (3xU4(2)):2 survivors.  G = even part of S3 x W(E6) (checked = library table).
# Builds every needed constituent as a Z G-lattice (permutation / coset modules), all invariant lattices (Plesken), and
# the glue exponents; then gzip routeA/a6_u42_lattices.jsonl and run scripts/a6_lattice_graph.py --u42.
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
# library character k  ->  values on cc
LibOnG := k -> Permuted(ValuesOfClassFunction(Irr(tL)[k]), tr.columns^-1);
Print("check: ", ForAll([1..NrConjugacyClasses(tL)], k -> LibOnG(k) in List(Irr(tG), ValuesOfClassFunction)), "\n");
Print("degrees 15..24: ", List([15..24], k -> Irr(tL)[k][1]), "\n");
# candidate G-sets: orbits on points of the degree-30 action and on pairs
Read("/home/user/e-type/gap/a3_cexp.g");
cc := ConjugacyClasses(tG);
# library character k  ->  values on cc
LibOnG := k -> Permuted(ValuesOfClassFunction(Irr(tL)[k]), tr.columns^-1);
Print("check: ", ForAll([1..NrConjugacyClasses(tL)], k -> LibOnG(k) in List(Irr(tG), ValuesOfClassFunction)), "\n");
Print("degrees 15..24: ", List([15..24], k -> Irr(tL)[k][1]), "\n");
# candidate G-sets: orbits on points of the degree-30 action and on pairs
Read("/home/user/e-type/gap/a3_cexp.g");
cc := ConjugacyClasses(tG); pts := [1..30];
osets := Concatenation(Orbits(G, pts), Orbits(G, Cartesian(pts, pts), OnTuples));
osets := Concatenation(osets, Filtered(Orbits(G, Cartesian(pts, pts, pts), OnTuples), O -> Length(O) <= 1500));
Act := function(x, g) if IsList(x) then return OnTuples(x, g); else return x^g; fi; end;
pcs := List(osets, O -> PermutationCharacter(G, O, Act));
lin := Filtered([1..NrConjugacyClasses(tL)], k -> Irr(tL)[k][1] = 1);
need := [3,4,5,6,7,8,9,10,11,12,13,15,16,17,18,19,20,23,24];
OS := OutputTextFile("/home/user/e-type/research/rank84-rank96/routeA/a6_u42_lattices.jsonl", false); SetPrintFormattingStatus(OS, false);
done := [];
for k in need do
  if k in done then continue; fi;
  tw := Set(List(lin, l -> Position(Irr(tL), Irr(tL)[k] * Irr(tL)[l])));
  found := fail;
  for k2 in tw do for i in [1..Length(osets)] do
    if found = fail and ScalarProduct(tG, ClassFunction(tG, LibOnG(k2)), pcs[i]) = 1 then found := [k2, i]; fi;
  od; od;
  if found = fail then Print(k, ": no multiplicity-one G-set found (twists ", tw, ")\n"); continue; fi;
  md := LGModule(G, cc, LibOnG(found[1]), osets[found[2]], Act);
  P := Set(Concatenation([2,3,5], Set(Factors(AbsInt(DeterminantMat(md.F))))));
  locs := List([2,3,5], p -> PleskenLocal(md.mats, p));
  globs := GlobalLattices(locs);
  Print(k, " (twists ", tw, "): dim ", md.dim, " via G-set of size ", Length(osets[found[2]]), ", local counts ", List(locs, Length), ", ", Length(globs), " lattices\n");
  for k2 in tw do LGExport2(OS, Concatenation("u42_", String(k2)), md, globs, P); od;
  UniteSet(done, tw);
od;
CloseStream(OS);
OS := OutputTextFile("/home/user/e-type/research/rank84-rank96/routeA/a6_u42_lattices.jsonl", true); SetPrintFormattingStatus(OS, false);
mx := MaximalSubgroupClassReps(G);
for K in Filtered(mx, K -> Index(G, K) = 40) do
  for K2 in MaximalSubgroupClassReps(K) do
    if Index(G, K2) <> 120 then continue; fi;
    pc := PermutationCharacter(G, K2);
    for k in [15, 16] do
      if ScalarProduct(tG, ClassFunction(tG, LibOnG(k)), pc) = 1 then
        hom := FactorCosetAction(G, K2);
        act := function(x, g) return x^Image(hom, g); end;
        md := LGModule(G, cc, LibOnG(k), [1..120], act);
        P := Set(Concatenation([2,3,5], Set(Factors(AbsInt(DeterminantMat(md.F))))));
        locs := List([2,3,5], p -> PleskenLocal(md.mats, p));
        globs := GlobalLattices(locs);
        Print(k, ": dim ", md.dim, " local counts ", List(locs, Length), " -> ", Length(globs), " lattices\n");
        LGExport2(OS, Concatenation("u42_", String(k)), md, globs, P);
      fi;
    od;
  od;
od;
CloseStream(OS);
Read("/home/user/e-type/research/rank84-rank96/routeA/a6_u42chars.g");
OC := OutputTextFile("/home/user/e-type/research/rank84-rank96/routeA/a6_u42_c.txt", false); SetPrintFormattingStatus(OC, false);
for x in U42 do
  Dd := GlueSetup(tL, x[2]);
  AppendTo(OC, x[1], "|", x[2], "|", List([1..Length(x[2])], i -> GlueExpS(Dd, List([1..Length(x[2])], j -> j = i))), "|", List(x[2], k -> Irr(tL)[k][1]), "|", x[3], "\n");
od;
CloseStream(OC);
QUIT;
