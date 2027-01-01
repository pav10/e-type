# Route A, A6h: structure of the 2-adic problem for 4612 = 2*56 (why the exponent-2 lemma fails and what does / does not close it).
# Parts: (1) 2-adic class distances and split lattices; (2) length-1 non-scalar glue census; (3) unimodular-slice sandwich bound.
LoadPackage("ctbllib");
Read("/home/user/e-type/gap/a6_lattice_graph.g");
Read("/home/user/e-type/research/rank84-rank96/routeA/a6_e2_group.g");
G := Group(GGENS); tG := CharacterTable(G); tL := CharacterTable("2^(1+6)_-.2^4.A5");
tr := TransformingPermutationsCharacterTables(tG, tL);
LibOnG := k -> Permuted(ValuesOfClassFunction(Irr(tL)[k]), tr.columns^-1);
P2 := Filtered(OrbitsDomain(G, Combinations(MovedPoints(G), 2), OnSets), o -> Length(o) = 960);
o := First(P2, o -> ScalarProduct(tG, ClassFunction(tG, LibOnG(56)), PermutationCharacter(G, o, OnSets)) = 1);
hom := ActionHomomorphism(G, o, OnSets);
md := LGModule(G, ConjugacyClasses(tG), LibOnG(56), [1..960], function(x, g) return x^Image(hom, g); end);
globs := GlobalLattices(List([2, 3, 5], p -> PleskenLocal(md.mats, p)));
info := List(globs, B -> GModuleByMats(List(md.mats, g -> B * g * B^-1 * One(GF(2))), GF(2)));
info := List(info, m -> [Length(MTX.BasisModuleEndomorphisms(m)), MTX.Dimension(MTX.InducedActionSubmodule(m, MTX.BasisSocle(m)))]);
Print("(dim End, dim socle) distribution: ", Collected(info), "\n");
best := Filtered([1..Length(globs)], i -> info[i] = Minimum(info)); Print("best ", best{[1..Minimum(5, Length(best))]}, " ", Minimum(info), "\n");
v2den := M -> Maximum(List(Flat(M), x -> Maximum(0, -(Valuation(NumeratorRat(x), 2) - Valuation(DenominatorRat(x), 2)))));
n := Length(globs); Gi := List(globs, B -> B^-1);
# t(Y,Y') = min t with Y' <= 2^-t Y : 2-adic denominators of Y' * Y^-1
T := List([1..n], i -> List([1..n], j -> v2den(globs[j] * Gi[i])));
d := List([1..n], i -> List([1..n], j -> T[i][j] + T[j][i]));
Print("2-adic distance distribution: ", Collected(Flat(d)), "  diameter ", Maximum(Flat(d)), "\n");
FNs := List(globs, B -> B * md.F * TransposedMat(B));
ub := List(FNs, A -> Minimum(DiagonalOfMat(LLLReducedGramMat(A).remainder)) * Minimum(DiagonalOfMat(LLLReducedGramMat(A^-1 * Lcm(List(Flat(A^-1), DenominatorRat))).remainder)) / Lcm(List(Flat(A^-1), DenominatorRat)));
# exponent-2 counterexample: Y >= N0 (scaled), Y not >= N0/2, Y not <= N0/2  <=>  t(N0,Y) >= 2 after scaling Y maximal
Print("classes at depth t(N0, Y) >= 2 (with Y scaled to contain N0 but not N0/2): ", Number([1..n], j -> T[1][j] + T[j][1] >= 2), "\n");
# split lattices Y (+) Y': best Theorem-I bound  (4/3) min_c ub_c 2^(d(c,Y)+d(c,Y'))
worst := 0; wp := 0;
for i in [1..n] do for j in [i..n] do
  b := 4/3 * Minimum(List([1..n], c -> ub[c] * 2^(d[c][i] + d[c][j])));
  if b > worst then worst := b; wp := [i, j, d[i][j]]; fi;
od; od;
Print("split lattices: worst Theorem-I bound ", worst, " = ", Float(worst), " at ", wp, "\n");
# length-1 glue census: edges (Xc < P, P/Xc simple) of the 2-adic graph, labelled by the simple type; a glue X1<P1 ~ X2<P2 is
# scalar-induced iff some 2^k has 2^k X1 <= X2 and X2 + 2^k P1 = P2.
F := GF(2); n := Length(globs);
edges := [];   # [class, P (basis), module of P/Xc]
for c in [1..n] do
  Xc := globs[c]; m := GModuleByMats(List(md.mats, g -> Xc * g * Xc^-1 * One(F)), F);
  for S in MTX.BasesMinimalSubmodules(m) do
    P := HermiteNormalFormIntegerMat(Concatenation(Xc, List(S, r -> List(r, IntFFE)) * Xc / 2) * 2) / 2;
    P := Filtered(P, r -> not IsZero(r));
    Add(edges, [c, P, MTX.InducedActionSubmodule(m, S)]);
  od;
od;
Print("edges ", Length(edges), "\n");
types := []; tp := [];
for e in edges do
  k := PositionProperty(types, t -> MTX.IsomorphismModules(t, e[3]) <> fail);
  if k = fail then Add(types, e[3]); k := Length(types); fi; Add(tp, k);
od;
Print("simple types: dims ", List(types, MTX.Dimension), " End dims ", List(types, t -> Length(MTX.BasisModuleEndomorphisms(t))), "\n");
Print("edges per type ", Collected(tp), "\n");
inL := function(A, B) return ForAll(Flat(A * B^-1), x -> Valuation(DenominatorRat(x), 2) = 0); end;   # lattice A <= B (2-adically)
covol := B -> AbsoluteValue(DeterminantMat(B));
scalar := function(i, j)
  local X1, P1, X2, P2, k;
  X1 := globs[edges[i][1]]; P1 := edges[i][2]; X2 := globs[edges[j][1]]; P2 := edges[j][2];
  for k in [-8..8] do
    if inL(2^k * X1, X2) and inL(2^k * P1, P2) and not inL(2^k * P1, X2) then return true; fi;
  od;
  return false;
end;
ns := 0; nsF2 := 0; tot := 0;
for i in [1..Length(edges)] do for j in [i..Length(edges)] do
  if tp[i] <> tp[j] then continue; fi;
  tot := tot + 1;
  if not scalar(i, j) then ns := ns + 1; if Length(MTX.BasisModuleEndomorphisms(types[tp[i]])) = 1 then nsF2 := nsF2 + 1; fi; fi;
od; od;
Print("same-type edge pairs ", tot, ", non-scalar (NS) pairs ", ns, " (of which End = F2: ", nsF2, ")\n");
# slices A = (X_c, 2^m F) even integral; D(A) = 2^-m X^# / X.  sigma(c, X, Y) = s(c,X) + t(c,Y).
n := Length(globs);
v2 := x -> Valuation(NumeratorRat(x), 2) - Valuation(DenominatorRat(x), 2);
vmin := M -> Minimum(List(Filtered(Flat(M), x -> x <> 0), v2));
Gi := List(globs, B -> B^-1);
FNs := List(globs, B -> B * md.F * TransposedMat(B));
ub := List(FNs, A -> Minimum(DiagonalOfMat(LLLReducedGramMat(A).remainder)) * Minimum(DiagonalOfMat(LLLReducedGramMat(A^-1 * Lcm(List(Flat(A^-1), DenominatorRat))).remainder)) / Lcm(List(Flat(A^-1), DenominatorRat)));
Dual := List([1..n], c -> FNs[c]^-1 * globs[c]);          # X^# basis (md coords), wrt F
# s(c, X) = min s with 2^s N_c <= X :  -vmin(N_c X^-1) ; t(c, Y) = min t with Y <= 2^-t N_c : -vmin(Y N_c^-1)
sv := function(c, Xb) return Maximum(0, 0) + (-vmin(globs[c] * Xb^-1)); end;
tv := function(c, Yb) return -vmin(Yb * Gi[c]); end;
slices := [];   # [class, m, exponent e, elementary divisor type, sigma vector over c]
for x in [1..n] do
  for m in [-12..12] do
    G2 := 2^m * FNs[x];
    if vmin(G2) < 0 or ForAny([1..Length(G2)], i -> v2(G2[i][i]) < 1) then continue; fi;   # even integral (2-adically)
    d := Lcm(List(Flat(G2), DenominatorRat));
    ed := Filtered(List(ElementaryDivisorsMat(G2 * d), y -> 2^Valuation(y, 2)), y -> y > 1);
    e := Maximum(Concatenation([0], List(ed, y -> Valuation(y, 2))));
    Yb := 2^-m * Dual[x];
    Add(slices, [x, m, e, Collected(ed), List([1..n], c -> sv(c, globs[x]) + tv(c, Yb))]);
  od;
od;
Print("even integral slice types: ", Length(slices), "  exponent distribution ", Collected(List(slices, s -> s[3])), "\n");
for ebnd in [0..4] do
  worst := 0; wp := fail;
  slsel := Filtered(slices, s -> s[3] <= ebnd);
  for a in slsel do for b in slsel do
    if a[4] <> b[4] then continue; fi;
    bd := 4/3 * Minimum(List([1..n], c -> ub[c] * 2^(a[5][c] + b[5][c])));
    if bd > worst then worst := bd; wp := [a{[1..4]}, b{[1..4]}]; fi;
  od; od;
  Print("slice exponent <= 2^", ebnd, ": worst bound ", worst, " = ", Float(worst), "\n");
od;
QUIT;
