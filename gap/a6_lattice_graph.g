# Route A, A6: lattice-graph bound -- tools.
# (1) LGModule: an integral basis of the psi-isotypic part of a permutation module (psi rational, multiplicity 1),
#     the generator matrices on it and the invariant Gram matrix (restriction of the standard form).
# (2) PleskenLocal: all G-invariant Z_p-lattices up to homothety, as sublattices N of Z^d = M0 with N not in p M0
#     (BFS through maximal sublattices: every invariant N in M0, N not in pM0, is reached by a maximal chain).
# (3) GlobalLattices: products of local choices (N = sum of i_q N_p, i_q the other local indices).

LGVector := function(G, cc, psivals, omega, act)
  # w = sum_g psi(g) e_{omega[1]^g}  (psi rational)
  local w, i, g, pos;
  w := List(omega, x -> 0);
  for i in [1..Length(cc)] do
    if psivals[i] = 0 then continue; fi;
    for g in AsList(cc[i]) do
      pos := Position(omega, act(omega[1], g)); w[pos] := w[pos] + psivals[i];
    od;
  od;
  return w;
end;

LGVectorStart := function(G, cc, psivals, omega, act, start)
  # w = sum_g psi(g) s^g for the start vector s = sum c_i e_{x_i} (start = list of [point, coefficient])
  local w, i, g, pos, sc;
  w := List(omega, x -> 0);
  for i in [1..Length(cc)] do
    if psivals[i] = 0 then continue; fi;
    for g in AsList(cc[i]) do
      for sc in start do pos := Position(omega, act(sc[1], g)); w[pos] := w[pos] + psivals[i] * sc[2]; od;
    od;
  od;
  return w;
end;

LGModule := function(arg)
  local G, cc, psivals, omega, act, w, gens, perms, B, rows, new, r, g, mats, F, d, v;
  G := arg[1]; cc := arg[2]; psivals := arg[3]; omega := arg[4]; act := arg[5];
  if Length(arg) = 6 then w := LGVectorStart(G, cc, psivals, omega, act, arg[6]);
  else w := LGVector(G, cc, psivals, omega, act); fi;
  if IsZero(w) then return fail; fi;
  gens := GeneratorsOfGroup(G);
  perms := List(gens, g -> Permutation(g, omega, act));
  B := HermiteNormalFormIntegerMat([w]);
  repeat
    rows := ShallowCopy(B);
    for r in B do for g in perms do Add(rows, Permuted(r, g^-1)); od; od;   # (v^g)_j = v_{j^(g^-1)}
    new := Filtered(HermiteNormalFormIntegerMat(rows), x -> not IsZero(x));
    d := Length(new) = Length(B) and new = B;
    B := new;
  until d;
  mats := List(perms, g -> List(B, r -> SolutionMat(B, Permuted(r, g^-1))));
  F := B * TransposedMat(B);
  return rec(B := B, mats := mats, F := F, dim := Length(B));
end;

LGNormal := function(N, p)
  local M;
  M := Filtered(HermiteNormalFormIntegerMat(N), x -> not IsZero(x));
  while ForAll(Flat(M), x -> x mod p = 0) do M := M / p; od;
  return M;
end;

PleskenLocal := function(mats, p)
  local d, seen, queue, N, Ninv, loc, md, subs, U, rows, Np, key;
  d := Length(mats[1]);
  seen := [IdentityMat(d)]; queue := [IdentityMat(d)];
  while queue <> [] do
    N := Remove(queue, 1); Ninv := N^-1;
    loc := List(mats, m -> N * m * Ninv);
    if not ForAll(Flat(loc), IsInt) then Error("lattice not invariant"); fi;
    md := GModuleByMats(List(loc, m -> m * One(GF(p))), GF(p));
    subs := MTX.BasesMaximalSubmodules(md);
    for U in subs do
      rows := Concatenation(p * IdentityMat(d), List(U, u -> List(u, IntFFE)));
      Np := LGNormal(rows * N, p);
      if not Np in seen then Add(seen, Np); Add(queue, Np); fi;
    od;
    if Length(seen) > 2000 then Error("too many lattices"); fi;
  od;
  return seen;
end;

LGIndex := N -> AbsInt(DeterminantMat(N));

GlobalLattices := function(locs)
  # locs: list (over primes) of lists of local lattices (p-power index in Z^d); returns all combinations
  local res, tup, idx, k, rows, d;
  d := Length(locs[1][1]); res := [];
  for tup in Cartesian(locs) do
    idx := List(tup, LGIndex); rows := [];
    for k in [1..Length(tup)] do Append(rows, Product(idx{Difference([1..Length(tup)], [k])}) * tup[k]); od;
    Add(res, Filtered(HermiteNormalFormIntegerMat(rows), x -> not IsZero(x)));
  od;
  return res;
end;

# (4) Export for the bound.  For each global lattice N (coordinates w.r.t. the module basis, Gram FN = N F N^T) and
#     each prime p in P: s_p = min v_p(FN), e_p = -min v_p(FN^-1).  Conditions (Theorem G) on L_S = (N, lambda F):
#       integral: v_p(lambda) >= -s_p;   p <> 5: c_p lambda^-1 N^# in N  <=>  v_p(lambda) <= v_p(c) - e_p;
#       p = 5 (c_5 = 1): M'_5 = lambda^-1 N^#_5 and 5 M' in N  <=>  v_5(lambda) <= 1 - e_5.
#     M' = N + 5-part of lambda^-1 N^# depends only on v_5(lambda); written as basis in N-coordinates.
LGExport := function(OS, tag, md_, globals, c, P)
  local N, FN, FNi, p, rng, v5, lam5, Di, u, Mp, first, val;
  val := function(M, p) return Minimum(List(Filtered(Flat(M), x -> x <> 0), x -> Valuation(NumeratorRat(x), p) - Valuation(DenominatorRat(x), p))); end;
  for N in globals do
    FN := N * md_.F * TransposedMat(N); FNi := FN^-1;
    rng := List(P, p -> [p, -val(FN, p), Valuation(c, p) - (-val(FNi, p))]);
    rng[Position(P, 5)][3] := 1 - (-val(FNi, 5));
    AppendTo(OS, "{\"tag\":\"", tag, "\",\"FN\":", FN, ",\"rng\":", rng, ",\"Mp\":[");
    first := true;
    for v5 in [rng[Position(P,5)][2]..rng[Position(P,5)][3]] do
      Di := (5^v5 * FN)^-1;
      u := Lcm(List(Flat(Di), DenominatorRat)); u := u / 5^Valuation(u, 5);
      Mp := HermiteNormalFormIntegerMat(Concatenation(5^20 * IdentityMat(Length(N)), 5^20 * u * Di)) / 5^20;
      if not first then AppendTo(OS, ","); fi; first := false;
      AppendTo(OS, "[", v5, ",", Mp, "]");
    od;
    AppendTo(OS, "]}\n");
  od;
end;

# (5) c-independent export: per lattice N, FN and [p, v_p-min(FN), v_p-min(FN^-1)]; M' bases for every v_5 that can
#     occur when c_5 = 1, i.e. -vmin(FN) <= v_5 <= 1 + vmin(FN^-1).
LGExport2 := function(OS, tag, md_, globals, P)
  local N, FN, FNi, v, vs, v5, Di, u, Mp, first;
  v := function(M, p) return Minimum(List(Filtered(Flat(M), x -> x <> 0), x -> Valuation(NumeratorRat(x), p) - Valuation(DenominatorRat(x), p))); end;
  for N in globals do
    FN := N * md_.F * TransposedMat(N); FNi := FN^-1;
    vs := List(P, p -> [p, v(FN, p), v(FNi, p)]);
    AppendTo(OS, "{\"tag\":\"", tag, "\",\"FN\":", FN, ",\"vs\":", vs, ",\"Mp\":[");
    first := true;
    for v5 in [-v(FN, 5)..1 + v(FNi, 5)] do
      Di := (5^v5 * FN)^-1;
      u := Lcm(List(Flat(Di), DenominatorRat)); u := u / 5^Valuation(u, 5);
      Mp := Filtered(HermiteNormalFormIntegerMat(Concatenation(5^20 * IdentityMat(Length(N)), 5^20 * u * Di)), x -> not IsZero(x)) / 5^20;
      if not first then AppendTo(OS, ","); fi; first := false;
      AppendTo(OS, "[", v5, ",", Mp, "]");
    od;
    AppendTo(OS, "]}\n");
  od;
end;

# ---- matrix-representation modules (for groups given by rational matrices) ----
# reps: list of functions g -> integer matrix (row convention v -> v*R(g)); the ambient is their Kronecker product,
# twisted by the rational linear character lam (values +-1 on classes of the perm image P).
LGModuleMat := function(Gm, iso, P, ccP, psivals, reps, lam)
  local R, gensm, amb, m, cls, order, V, C, S, x, om, Kc, v, B, rows, new, d, r, mats, X, eqs, i, j, sol, F, pos;
  R := function(g) local M, f; M := [[1]]; for f in reps do M := KroneckerProduct(M, f(g)); od; return M; end;
  gensm := List(GeneratorsOfGroup(Gm), g -> lam[PositionProperty(ccP, c -> Image(iso, g) in c)] * R(g));
  m := Length(gensm[1]);
  order := SortedList(List([2..Length(ccP)], i -> [Size(ccP[i]), i]));
  V := IdentityMat(m);   # rows spanning current joint eigenspace (rational)
  for x in order do
    if Length(V) = psivals[1] then break; fi;
    if x[1] > 3000 then break; fi;
    C := ccP[x[2]];
    S := lam[x[2]] * Sum(List(AsList(C), h -> R(PreImagesRepresentative(iso, h))));
    om := x[1] * psivals[x[2]] / psivals[1];
    Kc := NullspaceMat(S - om * IdentityMat(m));
    if Kc = [] then return fail; fi;
    V := SumIntersectionMat(V, Kc)[2];
  od;
  if Length(V) <> psivals[1] then return fail; fi;
  v := V[1] * Lcm(List(V[1], DenominatorRat)); v := v / Gcd(v);
  B := [v];
  repeat
    rows := ShallowCopy(B);
    for r in B do for X in gensm do Add(rows, r * X); od; od;
    d := Lcm(List(Flat(rows), DenominatorRat));
    new := Filtered(HermiteNormalFormIntegerMat(d * rows), x -> not IsZero(x)) / d;
    d := new = B; B := new;
  until d;
  if Length(B) <> psivals[1] then Error("spin dimension"); fi;
  mats := List(gensm, X -> List(B, r -> SolutionMat(B, r * X)));
  # invariant symmetric form on module coordinates (unique up to scalar)
  d := Length(B); pos := [];
  for i in [1..d] do for j in [i..d] do Add(pos, [i, j]); od; od;
  eqs := [];
  for X in mats do
    for i in [1..d] do for j in [i..d] do
      Add(eqs, List(pos, function(p) local t; t := X[i][p[1]] * X[j][p[2]]; if p[1] <> p[2] then t := t + X[i][p[2]] * X[j][p[1]]; fi; if p = [i, j] then t := t - 1; fi; return t; end));
    od; od;
  od;
  sol := NullspaceMat(TransposedMat(eqs));
  if Length(sol) <> 1 then Error("form not unique: ", Length(sol)); fi;
  F := NullMat(d, d);
  for i in [1..Length(pos)] do F[pos[i][1]][pos[i][2]] := sol[1][i]; F[pos[i][2]][pos[i][1]] := sol[1][i]; od;
  F := F * Lcm(List(Flat(F), DenominatorRat)); F := F / Gcd(Flat(F));
  if F[1][1] < 0 then F := -F; fi;
  return rec(B := B, mats := mats, F := F, dim := d);
end;

# Export for v_5(c) = e in es: Mp entries [e, v5, basis of N + 5^e * (5-part of the lambda F-dual)].
LGExport3 := function(OS, tag, md_, globals, P, es)
  local N, FN, FNi, v, vs, v5, Di, u, Mp, first, e;
  v := function(M, p) return Minimum(List(Filtered(Flat(M), x -> x <> 0), x -> Valuation(NumeratorRat(x), p) - Valuation(DenominatorRat(x), p))); end;
  for N in globals do
    FN := N * md_.F * TransposedMat(N); FNi := FN^-1;
    vs := List(P, p -> [p, v(FN, p), v(FNi, p)]);
    AppendTo(OS, "{\"tag\":\"", tag, "\",\"FN\":", FN, ",\"vs\":", vs, ",\"Mp\":[");
    first := true;
    for e in es do
    for v5 in [-v(FN, 5)..1 + e + v(FNi, 5)] do
      Di := (5^v5 * FN)^-1;
      u := Lcm(List(Flat(Di), DenominatorRat)); u := u / 5^Valuation(u, 5);
      Mp := Filtered(HermiteNormalFormIntegerMat(Concatenation(5^20 * IdentityMat(Length(N)), 5^(20 + e) * u * Di)), x -> not IsZero(x)) / 5^20;
      if not first then AppendTo(OS, ","); fi; first := false;
      AppendTo(OS, "[", e, ",", v5, ",", Mp, "]");
    od;
    od;
    AppendTo(OS, "]}\n");
  od;
end;

# representation g -> matrix of a built module (rows = module basis B inside the ambient rep Ramb)
LGModRep := function(md, Ramb)
  local piv, Bi;
  piv := [];
  for Bi in [1..Length(md.B[1])] do
    if RankMat(md.B{[1..Length(md.B)]}{Concatenation(piv, [Bi])}) > Length(piv) then Add(piv, Bi); fi;
    if Length(piv) = Length(md.B) then break; fi;
  od;
  Bi := (md.B{[1..Length(md.B)]}{piv})^-1;
  return g -> (md.B * Ramb(g)){[1..Length(md.B)]}{piv} * Bi;
end;
