# faithful constituents: permutation modules from subgroups U with U cap Z(G) = 1; minimal cyclic submodule of the psi-part.
LoadPackage("ctbllib"); Read("/home/user/e-type/gap/a6_lattice_graph.g"); Read(GFILE);
G := Group(GGENS); tG := CharacterTable(G); tL := CharacterTable(LIBNAME); irr := Irr(tL);
trn := TransformingPermutationsCharacterTables(tG, tL);
ccG := ConjugacyClasses(tG); ccL := List([1..Length(irr)], i -> ccG[i^(trn.columns^-1)]);
OnG := k -> Permuted(ValuesOfClassFunction(irr[k]), trn.columns^-1);
ClassOf := function(x) return PositionProperty(ccL, C -> x in C); end;
Zc := Centre(G); z := First(Elements(Zc), x -> Order(x) = 2);
reps := List(ConjugacyClassesSubgroups(G), Representative);
reps := Filtered(reps, U -> not z in U and Index(G, U) <= 8000); SortBy(reps, U -> Index(G, U));
Print(TAG, ": ", Length(reps), " subgroups avoiding z\n");
PC := function(U) local v, c; v := List(irr, x -> 0); for c in ConjugacyClasses(U) do v[ClassOf(Representative(c))] := v[ClassOf(Representative(c))] + Size(c); od; return v; end;
dist := [];
for k in FK do
  q := 0; mult := 0;
  repeat q := q + 1; if not IsBound(dist[q]) then dist[q] := PC(reps[q]); fi; mult := dist[q] * ValuesOfClassFunction(irr[k]) / Size(reps[q]); until mult > 0;
  hom := FactorCosetAction(G, reps[q]); best := fail;
  for st in [0..10] do
    if st = 0 then m2 := LGModule(G, ConjugacyClasses(tG), OnG(k), [1..Index(G, reps[q])], function(x, g) return x^Image(hom, g); end);
    else m2 := LGModule(G, ConjugacyClasses(tG), OnG(k), [1..Index(G, reps[q])], function(x, g) return x^Image(hom, g); end, [[1, 1], [1 + st, 1]]); fi;
    if m2 <> fail and (best = fail or m2.dim < best.dim) then best := m2; fi;
  od;
  Print(TAG, " chi", k, " index ", Index(G, reps[q]), " mult ", mult, " dim ", best.dim, " traces ok ",
        List(GGENS, g -> best.dim / irr[k][1] * irr[k][ClassOf(g)]) = List(best.mats, TraceMat), "\n");
  AppendTo(Concatenation("/home/user/e-type/research/rank84-rank96/routeA/a7_86/mats_", TAG, ".txt"), k, "|", best.mats, "\n");
od;
QUIT;
