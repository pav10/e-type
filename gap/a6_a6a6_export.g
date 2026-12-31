# Route A, A6f: export the 24-module (2.(A6xA6).2^2) in every lattice basis, plus eps on the generators (25 = 24 x eps),
# for the 2/3-adic glue test (scripts/a6_a6a6_glue.py).  The 25-lattices are the same Z-lattices with action eps*rho.
LoadPackage("ctbllib");
Read("/home/user/e-type/gap/a6_lattice_graph.g");
Read("/home/user/e-type/research/rank84-rank96/routeA/a6_a6a6_group.g");
Read("/home/user/e-type/research/rank84-rank96/routeA/a6_a6a6_K1440.g");
G := Group(GGENS); tG := CharacterTable(G); tL := CharacterTable("2.(A6xA6).2^2");
tr := TransformingPermutationsCharacterTables(tG, tL);
LibOnG := k -> Permuted(ValuesOfClassFunction(Irr(tL)[k]), tr.columns^-1);
cc := ConjugacyClasses(tG);
eps := First(Filtered(Irr(tG), x -> x[1] = 1), l -> ValuesOfClassFunction(Tensored([l], [ClassFunction(tG, LibOnG(24))])[1]) = LibOnG(25));
epsg := List(GGENS, g -> g^eps);
K := Subgroup(G, K1440); hom := FactorCosetAction(G, K);
md := LGModule(G, cc, LibOnG(24), [1..Index(G, K)], function(x, g) return x^Image(hom, g); end);
gm := md.mats; Print("gens ", Length(gm), " eps ", epsg, "\n");
# check that md.mats are the images of GGENS (or of their inverses/transposes) via the character
Print("trace check: ", List([1..Length(GGENS)], i -> [TraceMat(gm[i]), GGENS[i]^ClassFunction(tG, LibOnG(24))]), "\n");
locs := List([2, 3, 5], p -> PleskenLocal(md.mats, p)); globs := GlobalLattices(locs);
OS := OutputTextFile("/home/user/e-type/research/rank84-rank96/routeA/a6_a6a6_mods.jsonl", false); SetPrintFormattingStatus(OS, false);
for N in globs do
  AppendTo(OS, "{\"FN\":", N * md.F * TransposedMat(N), ",\"gens\":", List(gm, M -> N * M * N^-1), ",\"eps\":", epsg, "}\n");
od;
CloseStream(OS); Print(Length(globs), " lattices exported\n");
QUIT;
