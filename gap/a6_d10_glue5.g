# Route A, A6: D10 family, 5-adic factor data.  Re-exports the lattices (MeatAxe order is random, so lattices and
# factor data must come from one run) and writes, per (constituent, lattice, v5(lambda)), the mod-5 composition
# factor types of D/5D and of 5D, D = L_S^#/L_S.
Read("/home/user/e-type/gap/a6_lattice_graph.g");
Read("/home/user/e-type/research/rank84-rank96/routeA/a6_d10_mods.g");
p := 5; F5 := GF(5);
# reference factor types mod 5 (from the plain reductions)
types := [];
TypeOf := function(f) local pos;
  pos := PositionProperty(types, t -> MTX.Dimension(t) = MTX.Dimension(f) and MTX.IsomorphismModules(t, f) <> fail);
  if pos = fail then Add(types, f); pos := Length(types); fi; return pos; end;
for m in D10MODS do List(MTX.CompositionFactors(GModuleByMats(List(m[2], x -> x * One(F5)), F5)), TypeOf); od;
Print("types: ", Length(types), "\n");
SumLat := function(A, B) local d, M; M := Concatenation(A, B); d := Lcm(List(Flat(M), DenominatorRat));
  return Filtered(HermiteNormalFormIntegerMat(d * M), x -> not IsZero(x)) / d; end;
# composition factor types of X/Y (Y subset X, 5X subset Y, both G-invariant; mats in ambient coords)
Quot := function(XX, YY, mats)
  local Xi, loc, M, sub, S, Q;
  Xi := XX^-1;
  loc := List(mats, m -> XX * m * Xi);
  M := GModuleByMats(List(loc, x -> x * One(F5)), F5);
  sub := List(YY * Xi, r -> r * One(F5));
  if RankMat(sub) = Length(XX) then return []; fi;
  S := MTX.SubGModule(M, sub);
  if Length(S) = 0 then Q := M; else Q := MTX.InducedActionFactorModule(M, S); fi;
  return SortedList(List(MTX.CompositionFactors(Q), TypeOf));
end;
OS := OutputTextFile("/home/user/e-type/research/rank84-rank96/routeA/a6_d10_xy.txt", false); SetPrintFormattingStatus(OS, false);
OS2 := OutputTextFile("/home/user/e-type/research/rank84-rank96/routeA/a6_d10_lattices.jsonl", false); SetPrintFormattingStatus(OS2, false);
v := function(M, p) return Minimum(List(Filtered(Flat(M), x -> x <> 0), x -> Valuation(NumeratorRat(x), p) - Valuation(DenominatorRat(x), p))); end;
for m in D10MODS do
  k := m[1]; mats := m[2]; F := m[3];
  locs := List([2, 3, 5], q -> PleskenLocal(mats, q));
  globs := GlobalLattices(locs);
  LGExport3(OS2, Concatenation("d10_", String(k)), rec(mats := mats, F := F), globs, [2, 3, 5], [0, 1]);
  for j in [1..Length(globs)] do
    N := globs[j]; FN := N * F * TransposedMat(N); Mn := List(mats, x -> N * x * N^-1);
    for v5 in [-v(FN, 5)..2 + v(FN^-1, 5)] do
      A := 5^v5 * FN; Ad := A^-1; d := Length(A); Id := IdentityMat(d);
      if v(Ad, 5) < -2 then continue; fi;
      LL := SumLat(Id, 5 * Ad);              # L + 5 L^#
      Xs := Quot(SumLat(Id, Ad), LL, Mn);     # D/5D   (L^# = L^# + L, keeps only what matters 5-adically)
      Ys := Quot(LL, Id, Mn);                 # 5D
      AppendTo(OS, k, "|", j - 1, "|", v5, "|", FN[1][1], "|", Xs, "|", Ys, "\n");
    od;
  od;
od;
CloseStream(OS); CloseStream(OS2); QUIT;
