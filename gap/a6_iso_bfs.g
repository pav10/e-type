# Isotypic method for characters 2*chi (chi rational, absolutely irreducible).  V = W (x) Q^2, forms F (x) S.
# For a class N and a G-lattice L in V:  Lambda_in(N,L) = {w : N(x)w <= L},  Lambda_out(N,L) = least M with L <= N(x)M.
# Then  min L * min L^#  <=  (4/3) * gamma'(N)^2 * [Lambda_out : Lambda_in]   (gamma'(N)^2 = min N * min N^#),
# and the index is q-local and form-free.  IsoBFS enumerates all q-adic L normalised by Lambda_in(N0, L) = Z^2 (BFS through
# simple overlattices of N0 (+) N0; every normalised L is reached through normalised lattices) and records the spreads.
IsoKey := function(rows)
  local d; d := Lcm(List(Flat(rows), DenominatorRat));
  return [d, Filtered(HermiteNormalFormIntegerMat(rows * d), r -> not IsZero(r))];
end;
IsoLat := function(rows) local k; k := IsoKey(rows); return k[2] / k[1]; end;
IsoBFS := function(mats, Fm, classes, q, maxlev, outfile, arg...)
  local n, N0, N0i, F0, R2, C, D, Lin, Lout, spreads, seen, frontier, next, L, Li, gm, M, sub, Lp, k, lev, OS, nL, s, v, cnt, sel;
  if Length(arg) > 0 then sel := arg[1]; else sel := [1..Length(classes)]; fi;
  n := Length(mats[1]); N0 := classes[1]; N0i := N0^-1;
  F0 := N0 * Fm * TransposedMat(N0);
  R2 := List(mats, A -> DirectSumMat(N0 * A * N0i, N0 * A * N0i));
  C := List(classes, B -> B * N0i);
  D := List(C, B -> (B * F0 * TransposedMat(B))^-1 * B);
  Lin := function(c, Lb)
    local Lbi, cols, Cb;
    Lbi := Lb^-1;
    cols := Concatenation(List(C[c], v -> TransposedMat([Concatenation(v, 0 * v) * Lbi, Concatenation(0 * v, v) * Lbi])));
    Cb := IsoLat(cols);
    return TransposedMat(Cb^-1);
  end;
  Lout := function(c, Lb)
    local P, x;
    P := [];
    for x in Lb do Append(P, TransposedMat([x{[1..n]} * F0 * TransposedMat(D[c]), x{[n+1..2*n]} * F0 * TransposedMat(D[c])])); od;
    return IsoLat(P);
  end;
  spreads := Lb -> List(sel, c -> AbsoluteValue(DeterminantMat(Lin(c, Lb)) / DeterminantMat(Lout(c, Lb))));
  OS := OutputTextFile(outfile, false); SetPrintFormattingStatus(OS, false);
  L := IdentityMat(2 * n);
  seen := Set([IsoKey(L)]); frontier := [L]; nL := 0; cnt := [];
  for lev in [0..maxlev] do
    Add(cnt, Length(frontier));
    Print("level ", lev, ": ", Length(frontier), " lattices\n");
    next := [];
    for L in frontier do
      s := spreads(L); nL := nL + 1;
      AppendTo(OS, "[", lev, ",", s, "]\n");
      if lev = maxlev then continue; fi;
      Li := L^-1;
      gm := List(R2, A -> L * A * Li * One(GF(q)));
      M := GModuleByMats(gm, GF(q));
      for sub in MTX.BasesMinimalSubmodules(M) do
        Lp := IsoLat(Concatenation(L, List(sub, r -> List(r, IntFFE)) * L / q));
        k := IsoKey(Lp);
        if k in seen then continue; fi;
        AddSet(seen, k);
        if AbsoluteValue(DeterminantMat(Lin(1, Lp))) <> 1 then continue; fi;   # not normalised
        Add(next, Lp);
      od;
    od;
    frontier := next;
    if frontier = [] then break; fi;
  od;
  CloseStream(OS);
  return cnt;
end;
