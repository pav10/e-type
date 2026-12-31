# Route A, A6f: mod-3 reductions of the six 3-adic lattice classes of the 24-module vs. the eps-twisted reductions
# (= the 25-lattices).  A 3-glue between L_A (24) and L_B (25) needs N_A^#/3 ~ (N_B^#/3) x eps (see results/a6_lattice_graph.md).
Read("/home/user/e-type/research/rank84-rank96/routeA/a6_a6a6_mods.g");
F := GF(3);
M := List(MODS, gs -> GModuleByMats(List(gs, g -> g * One(F)), F));
Mt := List(MODS, gs -> GModuleByMats(List([1..Length(gs)], i -> EPSG[i] * gs[i] * One(F)), F));
Print("composition factor dims of N/3N: ", List(M, m -> List(MTX.CompositionFactors(m), MTX.Dimension)), "\n");
Print("socle dims N/3N: ", List(M, m -> MTX.Dimension(MTX.InducedActionSubmodule(m, MTX.BasisSocle(m)))), "\n");
tab := List([1..6], a -> List([1..6], b -> MTX.IsomorphismModules(M[a], Mt[b]) <> fail));
Print("iso N_a/3 ~ (N_b/3) x eps:\n"); for r in tab do Print(List(r, x -> x), "\n"); od;
tab0 := List([1..6], a -> List([1..6], b -> MTX.IsomorphismModules(M[a], M[b]) <> fail));
Print("control, untwisted iso N_a/3 ~ N_b/3:\n"); for r in tab0 do Print(r, "\n"); od;
cf := MTX.CompositionFactors(M[1]); Print("factor twist: S x eps among factors? ",
  List(cf, s -> List(cf, s2 -> MTX.IsomorphismModules(GModuleByMats(List([1..Length(s.generators)], i -> EPSG[i] * s.generators[i]), F), s2) <> fail)), "\n");
PrintTo("/home/user/e-type/results/a6_a6a6_mod3.txt", "twisted_iso_table := ", tab, ";\nuntwisted_iso_table := ", tab0, ";\n");
QUIT;
