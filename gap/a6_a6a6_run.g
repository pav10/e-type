# Route A, A6f: 2.(A6xA6).2^2, character 4521 = 24 + 25 (two rational faithful 32s, c = 5400 each).
# Both occur once in the coset module on an index-1440 subgroup (iterated maximal subgroups).
LoadPackage("ctbllib");
Read("/home/user/e-type/gap/a6_lattice_graph.g"); Read("/home/user/e-type/gap/a3_cexp.g");
Read("/home/user/e-type/research/rank84-rank96/routeA/a6_a6a6_group.g");
Read("/home/user/e-type/research/rank84-rank96/routeA/a6_a6a6_K1440.g");
G := Group(GGENS); tG := CharacterTable(G); tL := CharacterTable("2.(A6xA6).2^2");
tr := TransformingPermutationsCharacterTables(tG, tL);
LibOnG := k -> Permuted(ValuesOfClassFunction(Irr(tL)[k]), tr.columns^-1);
cc := ConjugacyClasses(tG);
K := Subgroup(G, K1440); hom := FactorCosetAction(G, K); Print("index ", Index(G, K), "\n");
MakeActF := function(h) return function(x, g) return x^Image(h, g); end; end;
OS := OutputTextFile("/home/user/e-type/research/rank84-rank96/routeA/a6_a6a6_lattices.jsonl", false); SetPrintFormattingStatus(OS, false);
for k in [24, 25] do
  md := LGModule(G, cc, LibOnG(k), [1..Index(G, K)], MakeActF(hom));
  locs := List([2, 3, 5], p -> PleskenLocal(md.mats, p)); globs := GlobalLattices(locs);
  P := Set(Concatenation([2,3,5], Set(Factors(AbsInt(DeterminantMat(md.F))))));
  Print(k, ": dim ", md.dim, " local counts ", List(locs, Length), " -> ", Length(globs), " lattices\n");
  LGExport3(OS, Concatenation("a6a6_", String(k)), md, globs, P, [2]);
od;
CloseStream(OS);
QUIT;
