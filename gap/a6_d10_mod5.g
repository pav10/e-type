# Route A, A6c: module-level 5-adic gluing test for the D10 survivors.
# For each admissible tuple (N_i, lambda_i), decide whether a G-submodule Gamma of (+) D_i[5] exists with
#   Gamma cap D_i[5] = 0, Gamma isotropic, mu(Gamma^perp') <= Gamma (Gamma^perp/Gamma elementary), sum dim D_i - 2 dim Gamma = 32.
# Gamma cap W_hub = 0 makes Gamma the graph of phi: U -> W_hub, U a submodule of (+)_{j != hub} W_j.
Read("/home/user/e-type/gap/a6_lattice_graph.g");
Read("/home/user/e-type/research/rank84-rank96/routeA/a6_d10_mods.g");
Read("/home/user/e-type/research/rank84-rank96/routeA/a6_d10_adm5.g");
F5 := GF(5); z5 := One(F5);
SumLat := function(A, B) local d, M; M := Concatenation(A, B); d := Lcm(List(Flat(M), DenominatorRat));
  return Filtered(HermiteNormalFormIntegerMat(d * M), x -> not IsZero(x)) / d; end;
QuotCoords := function(Xb, Yb, Mn)
  local d, Xi, C, SB, comp, k, T, Tinv, m, coord, reps, gm;
  d := Length(Xb); Xi := Xb^-1;
  C := List(Yb * Xi, r -> r * z5);
  SB := ShallowCopy(BaseMat(C)); comp := [];
  for k in [1..d] do
    if RankMat(Concatenation(SB, List(comp, i -> IdentityMat(d, F5)[i]), [IdentityMat(d, F5)[k]])) > Length(SB) + Length(comp) then Add(comp, k); fi;
  od;
  m := Length(comp);
  T := Concatenation(List(comp, i -> IdentityMat(d, F5)[i]), SB); Tinv := T^-1;
  coord := function(x) local c; c := x * Xi; if not ForAll(c, y -> DenominatorRat(y) mod 5 <> 0) then Error("not in X"); fi;
             return (c * z5 * Tinv){[1..m]}; end;
  reps := List(comp, i -> IdentityMat(d)[i] * Xb);
  gm := List(Mn, M -> List(reps, r -> coord(r * M)));
  return rec(reps := reps, coord := coord, mats := gm, dim := m);
end;
CompData := function(k, FN, lam)
  local m, F, glob, A, d, Id, Ld, LL, Xw, W, V, P, iota, mu, Mn, N;
  m := First(D10MODS, x -> x[1] = k); F := m[3];
  N := FN.N; A := lam * FN.FN; d := Length(A); Id := IdentityMat(d);
  Mn := List(m[2], x -> N * x * N^-1);
  Ld := A^-1; LL := SumLat(Id, 5 * Ld); Xw := (A * TransposedMat(LL))^-1;
  W := QuotCoords(Xw, Id, Mn); V := QuotCoords(Ld, LL, Mn);
  P := List(W.reps, w -> List(V.reps, v -> 5 * (w * A * v) * z5));
  iota := List(W.reps, w -> V.coord(w));
  mu := List(V.reps, v -> W.coord(5 * v));
  if W.dim = 0 then return rec(k := k, lam := lam, W := W, V := V, dimD := 0, P := [], iota := [], mu := [], B := [], gmod := fail); fi;
  return rec(k := k, lam := lam, W := W, V := V, P := P, iota := iota, mu := mu, B := P * TransposedMat(iota),
             dimD := V.dim + RankMat(mu), gmod := GModuleByMats(W.mats, F5));
end;
BlockDiag := function(L) local n, M, o, X; n := Sum(L, Length); M := NullMat(n, n, F5); o := 0;
  for X in L do if Length(X) > 0 then M{[o+1..o+Length(X)]}{[o+1..o+Length(X[1])]} := X; fi; o := o + Length(X); od; return M; end;
# all global lattices for constituent k, matched to exported FN
LatsFor := function(k)
  local m, locs, globs;
  m := First(D10MODS, x -> x[1] = k);
  locs := List([2, 3, 5], q -> PleskenLocal(m[2], q)); globs := GlobalLattices(locs);
  return List(globs, N -> rec(N := N, FN := N * m[3] * TransposedMat(N)));
end;
GLUESTAT := rec();
GStat := function(r) if not IsBound(GLUESTAT.(r)) then GLUESTAT.(r) := 0; fi; GLUESTAT.(r) := GLUESTAT.(r) + 1; end;
GlueTest := function(comps, target)   # comps: list of CompData, hub = comps[1]; target = dim_F5 of (L^#/L)_5
  local h, O, dimsW, offs, MS, subs, tgt, U, MU, H, r, c, phi, G, ok, j, blk, K, Bd, Pd, Mud, perp, img, nU, cnt, tries, Uc;
  h := comps[1]; O := comps{[2..Length(comps)]};
  tgt := Sum(comps, x -> x.dimD) - target;
  if tgt < 0 or tgt mod 2 = 1 then GStat("dimcount"); return fail; fi; tgt := tgt / 2;
  if ForAny(O, x -> x.W.dim = 0) then GStat("zeroD"); return fail; fi;    # a component with D = 0 cannot be glued (and is excluded upstream)
  dimsW := List(O, x -> x.W.dim); offs := List([0..Length(O)], i -> Sum(dimsW{[1..i]}));
  MS := GModuleByMats(List([1..Length(h.W.mats)], g -> BlockDiag(List(O, x -> x.W.mats[g]))), F5);
  subs := Filtered(MTX.BasesSubmodules(MS), U -> Length(U) = tgt);
  if subs = [] then GStat("noU"); fi;
  Bd := BlockDiag(List(comps, x -> x.B)); Pd := BlockDiag(List(comps, x -> x.P)); Mud := BlockDiag(List(comps, x -> x.mu));
  tries := 0;
  for U in subs do
    # pi_j(U) must contain 5D_j = im mu_j
    if not ForAll([1..Length(O)], j -> O[j].dimD = O[j].W.dim or
         RankMat(Concatenation(List(U, u -> u{[offs[j]+1..offs[j+1]]}), O[j].mu)) = RankMat(List(U, u -> u{[offs[j]+1..offs[j+1]]}))) then GStat("U_no5D"); continue; fi;
    MU := MTX.InducedActionSubmodule(MS, U);
    H := MTX.BasisModuleHomomorphisms(MU, h.gmod);
    r := Length(H);
    if r = 0 then GStat("U_nohom"); continue; fi;
    for c in Tuples(Elements(F5), r) do
      tries := tries + 1;
      phi := Sum([1..r], i -> c[i] * H[i]);
      G := List([1..Length(U)], i -> Concatenation(phi[i], U[i]));
      if not IsZero(G * Bd * TransposedMat(G)) then GStat("phi_notisotropic"); continue; fi;
      if RankMat(Concatenation(phi, h.mu)) > RankMat(phi) then GStat("phi_no5Dhub"); continue; fi;
      ok := true;
      for j in [1..Length(O)] do                                                        # Gamma cap W_j = 0
        blk := Difference([1..Length(U[1])], [offs[j]+1..offs[j+1]]);
        if blk = [] then K := IdentityMat(Length(U), F5); else K := NullspaceMat(List(U, u -> u{blk})); fi;
        if Length(K) > 0 and RankMat(K * phi) < Length(K) then ok := false; break; fi;
      od;
      if not ok then GStat("phi_meetsW"); continue; fi;
      perp := NullspaceMat(TransposedMat(G * Pd));                                      # Gamma^perp' in (+) V_i
      img := perp * Mud;
      if Length(img) > 0 and RankMat(Concatenation(G, img)) > Length(G) then GStat("phi_notelementary"); continue; fi;
      return rec(U := U, phi := phi, tries := tries);
    od;
  od;
  return fail;
end;
