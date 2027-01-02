# inputs: GFILE, LIBNAME, KS (constituent indices), TAG.  Outputs mats_TAG.txt (k|mats) and ord_TAG.txt (k|lam|p|lattices|maxorder|maxexp)
LoadPackage("ctbllib"); Read("/home/user/e-type/gap/a6_lattice_graph.g"); Read(GFILE);
G := Group(GGENS); tG := CharacterTable(G); tL := CharacterTable(LIBNAME); irr := Irr(tL);
trn := TransformingPermutationsCharacterTables(tG, tL);
ccG := ConjugacyClasses(tG); ccL := List([1..Length(irr)], i -> ccG[i^(trn.columns^-1)]);
PL := function(mats, p)
  local d, seen, queue, N, Ninv, loc, md0, subs, U, rows, Np;
  d := Length(mats[1]); seen := [IdentityMat(d)]; queue := [IdentityMat(d)];
  while queue <> [] do
    N := Remove(queue, 1); Ninv := N^-1; loc := List(mats, m -> N * m * Ninv);
    md0 := GModuleByMats(List(loc, m -> m * One(GF(p))), GF(p));
    for U in MTX.BasesMaximalSubmodules(md0) do
      rows := Concatenation(p * IdentityMat(d), List(U, u -> List(u, IntFFE))); Np := LGNormal(rows * N, p);
      if not Np in seen then Add(seen, Np); Add(queue, Np); fi;
    od;
    if Length(seen) > 2500 then return fail; fi;
  od;
  return seen;
end;
OnG := k -> Permuted(ValuesOfClassFunction(irr[k]), trn.columns^-1);
ClassOf := function(x) return PositionProperty(ccL, C -> x in C); end;
PC := function(U) local v, c; v := List(irr, x -> 0); for c in ConjugacyClasses(U) do v[ClassOf(Representative(c))] := v[ClassOf(Representative(c))] + Size(c); od; return v; end;
mx := MaximalSubgroupClassReps(G); pool := ShallowCopy(mx);
for M in mx do if Index(G, M) < 200 then Append(pool, MaximalSubgroupClassReps(M)); fi; od;
pool := Filtered(pool, U -> Index(G, U) <= 6000); SortBy(pool, U -> Index(G, U));
Print(TAG, ": pool of ", Length(pool), " subgroups\n");
dist := []; lins := Filtered(KS, k -> irr[k][1] = 1);
OM := OutputTextFile(Concatenation("/home/user/e-type/research/rank84-rank96/routeA/a7_86/mats_", TAG, ".txt"), false); SetPrintFormattingStatus(OM, false);
OO := OutputTextFile(Concatenation("/home/user/e-type/research/rank84-rank96/routeA/a7_86/ord_", TAG, ".txt"), false); SetPrintFormattingStatus(OO, false);
for k in KS do
  md := fail; q := 0;
  while md = fail do
    q := q + 1;
    if q > Length(pool) then
      # Schur index > 1: cyclic submodules of the psi-isotypic part of the smallest permutation module containing psi
      if not IsBound(extra) then
        extra := [];
        for pp in [3, 5] do Sy := SylowSubgroup(G, pp); Add(extra, Normalizer(G, Sy)); Add(extra, Sy); Append(extra, MaximalSubgroupClassReps(Normalizer(G, Sy))); od;
        extra := Filtered(extra, U -> Index(G, U) <= 20000); SortBy(extra, U -> Index(G, U)); Append(pool, extra);
      fi;
      for j in [1..Length(pool)] do if not IsBound(dist[j]) then dist[j] := PC(pool[j]); fi; od;
      q := First([1..Length(pool)], j -> dist[j] * ValuesOfClassFunction(irr[k]) > 0);
      hom := FactorCosetAction(G, pool[q]); best := fail;
      for st in [1..12] do
        m2 := LGModule(G, ConjugacyClasses(tG), OnG(k), [1..Index(G, pool[q])], function(x, g) return x^Image(hom, g); end, [[1, 1], [1 + st, 1]]);
        if m2 <> fail and (best = fail or m2.dim < best.dim) then best := m2; fi;
      od;
      md := best; break;
    fi;
    if not IsBound(dist[q]) then dist[q] := PC(pool[q]); fi;
    if dist[q] * ValuesOfClassFunction(irr[k]) / Size(pool[q]) = 1 then
      hom := FactorCosetAction(G, pool[q]);
      md := LGModule(G, ConjugacyClasses(tG), OnG(k), [1..Index(G, pool[q])], function(x, g) return x^Image(hom, g); end);
    fi;
  od;
  if List(GGENS, g -> md.dim / irr[k][1] * irr[k][ClassOf(g)]) <> List(md.mats, TraceMat) then Error("trace ", k); fi;
  AppendTo(OM, k, "|", md.mats, "\n"); Print(TAG, " chi", k, " dim ", md.dim, " via index ", Index(G, pool[q]), "\n");
  if irr[k][1] = 1 or md.dim > irr[k][1] then continue; fi;
  for p in Filtered([2, 3, 5], p -> Size(G) mod p = 0) do
    locs := PL(md.mats, p);
    if locs = fail then Print(TAG, " chi", k, " p=", p, ": too many lattices, skipped\n"); continue; fi;
    for lam in lins do
      lv := List(GGENS, g -> irr[lam][ClassOf(g)]);
      D := List([1..Length(GGENS)], i -> md.mats[i] - lv[i] * md.mats[i]^0);
      mo := 0; me := 0;
      for N in locs do
        Ni := N^-1; ed := Filtered(ElementaryDivisorsMat(TransposedMat(Concatenation(List(D, x -> TransposedMat(N * x * Ni))))), x -> x <> 0);
        if Length(ed) < md.dim then Error("fixed"); fi;
        mo := Maximum(mo, Sum(ed, x -> Valuation(x, p))); me := Maximum(me, Maximum(List(ed, x -> Valuation(x, p))));
      od;
      AppendTo(OO, k, "|", lam, "|", p, "|", Length(locs), "|", mo, "|", me, "\n");
    od;
  od;
od;
QUIT;
