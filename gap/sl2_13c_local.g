# Local structure of an SL2(13)-lattice N in the 72-dimensional representation (PLAN 8.25).
# Input: DATA := rec(gens := [S, T], rho := ..., primes := [...], out := "file")   (row convention, N-coordinates).
# For each prime p: N/pN is split by the idempotents of Z[rho]/p (one for each root of x^3+x^2-2x-1 mod p when p splits);
# for each component the composition factors (dimension, degree of the splitting field, multiplicity) and all maximal
# submodules are computed with the MeatAxe.  Each maximal submodule X gives the sublattice  X + (other components) + pN,
# written as a row basis in Hermite normal form.
JsonMat := function(M) return ReplacedString(ReplacedString(String(M), " ", ""), "\n", ""); end;
RunLocal := function(DATA)
  local n, first, p, Fp, one, x, rts, rhop, Id, comps, k, Em, bas, rest, mats, module, cf, cfd, subs, i, sub, gen, C;
  n := Length(DATA.rho);
  PrintTo(DATA.out, "[");
  first := true;
  for p in DATA.primes do
    Fp := GF(p); one := One(Fp);
    x := Indeterminate(Fp, "x");
    rts := Set(List(Filtered(Factors(x^3 + x^2 - 2*x - 1), f -> Degree(f) = 1), f -> -Value(f, Zero(Fp))));
    rhop := DATA.rho * one; Id := IdentityMat(n, Fp);
    if Length(rts) = 3 then
      comps := List(rts, r -> Product(Filtered(rts, s -> s <> r), s -> (rhop - s * Id) / (r - s)));
    else
      rts := [Zero(Fp)]; comps := [Id];
    fi;
    for k in [1..Length(comps)] do
      Em := comps[k];
      bas := BaseMat(Em);                                     # basis of the image (rows), an invariant subspace
      rest := BaseMat(Id - Em);
      mats := List(DATA.gens, X -> List(bas, b -> SolutionMat(bas, b * (X * one))));
      module := GModuleByMats(mats, Fp);
      cf := MTX.CollectedFactors(module);
      cfd := List(cf, c -> [MTX.Dimension(c[1]), MTX.DegreeSplittingField(c[1]), c[2]]);
      subs := MTX.BasesMaximalSubmodules(module);
      if not first then AppendTo(DATA.out, ","); fi; first := false;
      AppendTo(DATA.out, "{\"p\":", p, ",\"root\":", IntFFE(rts[k]), ",\"dim\":", Length(bas), ",\"factors\":", JsonMat(cfd), ",\"subs\":[");
      for i in [1..Length(subs)] do
        sub := subs[i];
        if Length(sub) > 0 then gen := List(sub * bas, r -> List(r, IntFFE)); else gen := []; fi;
        C := Concatenation(gen, List(rest, r -> List(r, IntFFE)), p * IdentityMat(n));
        C := HermiteNormalFormIntegerMat(C){[1..n]};
        if i > 1 then AppendTo(DATA.out, ","); fi;
        AppendTo(DATA.out, "{\"codim\":", Length(bas) - Length(sub), ",\"basis\":", JsonMat(C), "}");
      od;
      AppendTo(DATA.out, "]}");
    od;
  od;
  AppendTo(DATA.out, "]\n");
end;
RunLocal(DATA);
QUIT;
