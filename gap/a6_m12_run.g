# Route A, A6j: 2x2.M12 (character 4660 = 20 + 20 + 12 + 12, constituents 31(+33), 32(+34), 35, 36).
# G = C2 x 2.M12 (perfect group library, degree 26; table checked against the library).  The rational abs. irreducible
# 12s (chi35, chi36; c = 16) are exported for Theorem G from the coset action on an index-48 subgroup.
LoadPackage("ctbllib");
Read("/home/user/e-type/gap/a6_lattice_graph.g"); Read("/home/user/e-type/gap/a3_cexp.g");
Read("/home/user/e-type/research/rank84-rank96/routeA/a6_m12_group.g");
G := Group(GGENS); tG := CharacterTable(G); tL := CharacterTable("2x2.M12");
tr := TransformingPermutationsCharacterTables(tG, tL);
LibOnG := k -> Permuted(ValuesOfClassFunction(Irr(tL)[k]), tr.columns^-1);
cc := ConjugacyClasses(tG);
Dd := GlueSetup(tL, [31, 32, 35, 36]);
cs := List([1..4], i -> GlueExpS(Dd, List([1..4], j -> j = i)));
Print("c's ", cs, "\n");
PrintTo("/home/user/e-type/research/rank84-rank96/routeA/a6_m12_c.txt", "4660|[31,32,35,36]|", cs, "|[20,20,12,12]|[1,1,1,1]\n");
OS := OutputTextFile("/home/user/e-type/research/rank84-rank96/routeA/a6_m12_lattices.jsonl", false); SetPrintFormattingStatus(OS, false);
MODS := rec();
U := First(List(ConjugacyClassesSubgroups(G), Representative), function(U) local pc;
  if Index(G, U) <> 48 then return false; fi;
  pc := PermutationCharacter(G, U);
  return ForAll([35, 36], k -> ScalarProduct(tG, pc, ClassFunction(tG, LibOnG(k))) = 1); end);
hom := FactorCosetAction(G, U);
for k in [35, 36] do
  md := LGModule(G, cc, LibOnG(k), [1..48], function(x, g) return x^Image(hom, g); end);
  locs := List([2, 3, 5, 11], p -> PleskenLocal(md.mats, p)); globs := GlobalLattices(locs);
  P := Set(Concatenation([2, 3, 5, 11], Set(Factors(AbsInt(DeterminantMat(md.F))))));
  Print("m12_", k, ": dim ", md.dim, " local counts ", List(locs, Length), " -> ", Length(globs), " lattices\n");
  LGExport2(OS, Concatenation("m12_", String(k)), md, globs, P);
  MODS.(Concatenation("m12_", String(k))) := md;
od;
CloseStream(OS);
PrintTo("/home/user/e-type/research/rank84-rank96/routeA/a6_m12_mods.g", "M12MODS := ", List(RecNames(MODS), n -> [n, MODS.(n).mats, MODS.(n).F]), ";\n");
QUIT;
