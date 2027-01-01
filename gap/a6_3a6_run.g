# 3^4.A6.D8 (4707, 4753 = chi33/chi34 (60) + 2*chi5): K = ker chi5 = 3^4.A6.  For every 3-local class A of the 60, the
# elementary divisors of [g - 1 : g in gens(K)] give (A (x) Q_3 / A)^K; exponent 3 => glue exponent 3.
LoadPackage("ctbllib"); Read("/home/user/e-type/gap/a6_lattice_graph.g");
Read("/home/user/e-type/research/rank84-rank96/routeA/a6_3a6_group.g"); Read("/home/user/e-type/research/rank84-rank96/routeA/a6_3a6_subs.g");
G := Group(GGENS); tG := CharacterTable(G); tL := CharacterTable("3^4.A6.D8");
trn := TransformingPermutationsCharacterTables(tG, tL);
LibOnG := k -> Permuted(ValuesOfClassFunction(Irr(tL)[k]), trn.columns^-1);
cc := ConjugacyClasses(tG);
# kernel of chi5
chi5 := LibOnG(5); K := NormalClosure(G, Group(List(Filtered([1..Length(cc)], i -> chi5[i] = 2), i -> Representative(cc[i]))));
Print("|K| = ", Size(K), "\n");
res := [];
for k in [33, 34] do
  U := Group(First(FOUND, f -> f[1] = 360 and f[2][k - 32] = 2)[3]);
  vecs := Elements(GF(3)^4); mI := PermList(List(vecs, v -> Position(vecs, -v)));
  U := ClosureGroup(U, mI);
  Print("index ", Index(G, U), "  multiplicity ", ScalarProduct(tG, PermutationCharacter(G, U), ClassFunction(tG, LibOnG(k))), "\n");
  hom := FactorCosetAction(G, U);
  md := fail; st := 0;
  repeat
    md := LGModule(G, cc, LibOnG(k), [1..Index(G, U)], function(x, g) return x^Image(hom, g); end, [[1, 1], [1 + st, 1]]);
    Print("chi", k, " start ", st, ": dim ", md.dim, "\n"); st := st + 1;
  until md.dim = 60 or st > 20;
  mh := GroupHomomorphismByImagesNC(G, Group(md.mats), GGENS, md.mats);
  Kmats := List(GeneratorsOfGroup(K), g -> Image(mh, g));
  locs := PleskenLocal(md.mats, 3);
  Print("chi", k, ": 3-local classes ", Length(locs), "\n");
  for Nb in locs do
    Ni := Nb^-1;
    C := Concatenation(List(Kmats, m -> TransposedMat(Nb * m * Ni - IdentityMat(60))));   # columns = (g-1) ; x C = 0
    ed := ElementaryDivisorsMat(TransposedMat(C));
    ed3 := List(Filtered(ed, d -> d <> 0), d -> 3^Valuation(d, 3));
    Add(res, [k, Collected(ed3), Number(ed, d -> d = 0)]);
    Print("   (A tensor Q/A)^K 3-part: ", Collected(Filtered(ed3, d -> d > 1)), "  rank defect ", Number(ed, d -> d = 0), "\n");
  od;
od;
QUIT;
