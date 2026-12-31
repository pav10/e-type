# Route A, A6e: 2^(1+6)_-.2^4.A5 (subgroup of Suz).  G = twisted preimage of 2^4:A5 in 2^(1+6)_-.U4(2), built from the
# normaliser of 2^(1+6)_- in GL(8,3) and a fibre product with Sp4(3) (gap/a6_e2_build.g); table checked = library.
LoadPackage("ctbllib");
Read("/home/user/e-type/gap/a6_lattice_graph.g"); Read("/home/user/e-type/gap/a3_cexp.g");
Read("/home/user/e-type/research/rank84-rank96/routeA/a6_e2_group.g");
G := Group(GGENS); tG := CharacterTable(G); tL := CharacterTable("2^(1+6)_-.2^4.A5");
tr := TransformingPermutationsCharacterTables(tG, tL);
LibOnG := k -> Permuted(ValuesOfClassFunction(Irr(tL)[k]), tr.columns^-1);
cc := ConjugacyClasses(tG);
# glue exponents, rational components as Galois orbits
for cons in [[56,46,25,2,3], [56,46,25,14,15], [56,47,25,2,3], [56,47,25,14,15]] do
  Dd := GlueSetup(tL, cons);
  Print(cons, ": c(32) = ", GlueExpS(Dd, [true,false,false,false,false]), " c(16) = ", GlueExpS(Dd, [false,true,false,false,false]),
        " c(10) = ", GlueExpS(Dd, [false,false,true,false,false]), " c(6) = ", GlueExpS(Dd, [false,false,false,true,true]), "\n");
od;
OS := OutputTextFile("/home/user/e-type/research/rank84-rank96/routeA/a6_e2_lattices.jsonl", false); SetPrintFormattingStatus(OS, false);
Build := function(tag, psivals, omega, act)
  local md, locs, globs, P;
  md := LGModule(G, cc, psivals, omega, act);
  locs := List([2, 3, 5], p -> PleskenLocal(md.mats, p)); globs := GlobalLattices(locs);
  P := Set(Concatenation([2,3,5], Set(Factors(AbsInt(DeterminantMat(md.F))))));
  Print(tag, ": dim ", md.dim, " local counts ", List(locs, Length), " -> ", Length(globs), " lattices\n");
  LGExport2(OS, tag, md, globs, P);
  return md;
end;
MODS := rec();
MakeActF := function(hom) return function(x, g) return x^Image(hom, g); end; end;
# coset modules of index 32 / 20 (second-level maximal subgroups)
mx := MaximalSubgroupClassReps(G);
want := [["e2_46", [46]], ["e2_47", [47]], ["e2_25", [25]]];
for K in mx do if Index(G, K) <= 64 then for K2 in MaximalSubgroupClassReps(K) do
  pc := PermutationCharacter(G, K2);
  for w in want do
    if not IsBound(MODS.(w[1])) and ForAll(w[2], k -> ScalarProduct(tG, ClassFunction(tG, LibOnG(k)), pc) = 1) and Index(G, K2) <= 64 then
      hom := FactorCosetAction(G, K2);
      MODS.(w[1]) := Build(w[1], Sum(w[2], LibOnG), [1..Index(G, K2)], MakeActF(hom));
    fi;
  od;
od; fi; od;
# the faithful 32 from the 960 pair orbit
P2 := Filtered(Orbits(G, Combinations(MovedPoints(G), 2), OnSets), o -> Length(o) = 960);
o := First(P2, o -> ScalarProduct(tG, ClassFunction(tG, LibOnG(56)), PermutationCharacter(G, o, OnSets)) = 1);
hom := ActionHomomorphism(G, o, OnSets);
MODS.e2_56 := Build("e2_56", LibOnG(56), [1..960], MakeActF(hom));
CloseStream(OS);
PrintTo("/home/user/e-type/research/rank84-rank96/routeA/a6_e2_mods.g", "E2MODS := ", List(RecNames(MODS), n -> [n, MODS.(n).mats, MODS.(n).F]), ";\n");
QUIT;
