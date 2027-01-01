# Isotypic method on 3080 = 2*24 of 2.(A6xA6).2^2 (and 4522 = its eps-twist).  q = 3 (classes at 2, 5 are unique).
LoadPackage("ctbllib");
Read("/home/user/e-type/gap/a6_lattice_graph.g"); Read("/home/user/e-type/gap/a6_iso_bfs.g");
Read("/home/user/e-type/research/rank84-rank96/routeA/a6_a6a6_group.g");
Read("/home/user/e-type/research/rank84-rank96/routeA/a6_a6a6_K1440.g");
G := Group(GGENS); tG := CharacterTable(G); tL := CharacterTable("2.(A6xA6).2^2");
tr := TransformingPermutationsCharacterTables(tG, tL);
LibOnG := k -> Permuted(ValuesOfClassFunction(Irr(tL)[k]), tr.columns^-1);
K := Subgroup(G, K1440); hom := FactorCosetAction(G, K);
md := LGModule(G, ConjugacyClasses(tG), LibOnG(24), [1..Index(G, K)], function(x, g) return x^Image(hom, g); end);
locs := List([2, 3, 5], p -> PleskenLocal(md.mats, p)); globs := GlobalLattices(locs);
Print("local counts ", List(locs, Length), "\n");
for B in globs do Print("class vs N0: denominators/numerators primes ", Set(Factors(Lcm(List(Flat(B * globs[1]^-1), DenominatorRat)))), "\n"); od;
PrintTo("/home/user/e-type/results/a6_iso_3080_classes.txt", "FN := ", List(globs, B -> B * md.F * TransposedMat(B)), ";\n");
cnt := IsoBFS(md.mats, md.F, globs, 3, 14, "/home/user/e-type/results/a6_iso_3080_spreads.txt");
Print("counts per level ", cnt, "\n");
QUIT;
