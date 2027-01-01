# Isotypic method on 4612 = 2*56 of 2^(1+6)_-.2^4.A5.  q = 2 (classes at 3, 5 unique; checked absolutely irreducible).
LoadPackage("ctbllib");
Read("/home/user/e-type/gap/a6_lattice_graph.g"); Read("/home/user/e-type/gap/a6_iso_bfs.g");
Read("/home/user/e-type/research/rank84-rank96/routeA/a6_e2_group.g");
G := Group(GGENS); tG := CharacterTable(G); tL := CharacterTable("2^(1+6)_-.2^4.A5");
tr := TransformingPermutationsCharacterTables(tG, tL);
LibOnG := k -> Permuted(ValuesOfClassFunction(Irr(tL)[k]), tr.columns^-1);
P2 := Filtered(OrbitsDomain(G, Combinations(MovedPoints(G), 2), OnSets), o -> Length(o) = 960);
o := First(P2, o -> ScalarProduct(tG, ClassFunction(tG, LibOnG(56)), PermutationCharacter(G, o, OnSets)) = 1);
hom := ActionHomomorphism(G, o, OnSets);
md := LGModule(G, ConjugacyClasses(tG), LibOnG(56), [1..960], function(x, g) return x^Image(hom, g); end);
locs := List([2, 3, 5], p -> PleskenLocal(md.mats, p)); globs := GlobalLattices(locs);
Print("local counts ", List(locs, Length), " globals ", Length(globs), "\n");
for p in [3, 5] do m := GModuleByMats(List(md.mats, g -> (globs[1] * g * globs[1]^-1) * One(GF(p))), GF(p));
  Print("56 mod ", p, ": absolutely irreducible ", MTX.IsAbsolutelyIrreducible(m), "\n"); od;
# classes to evaluate: N0 plus those with small LLL upper bound for gamma'^2 (a subset only weakens the bound: still rigorous)
FNs := List(globs, B -> B * md.F * TransposedMat(B));
ub := List(FNs, A -> Minimum(DiagonalOfMat(LLLReducedGramMat(A).remainder)) * Minimum(DiagonalOfMat(LLLReducedGramMat(A^-1 * Lcm(List(Flat(A^-1), DenominatorRat))).remainder)) / Lcm(List(Flat(A^-1), DenominatorRat)));
sel := Concatenation([1], Filtered([2..Length(globs)], i -> ub[i] <= 2));
Print("LLL upper bounds: ", Collected(ub), "\nselected classes ", sel, " with ub ", ub{sel}, "\n");
PrintTo("/home/user/e-type/results/a6_iso_4612_classes.txt", "FN := ", FNs{sel}, ";\n");
cnt := IsoBFS(md.mats, md.F, globs, 2, 30, "/home/user/e-type/results/a6_iso_4612_spreads.txt", sel);
Print("counts per level ", cnt, "\n");
QUIT;
