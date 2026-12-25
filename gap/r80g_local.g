# (r80g) copy of gap/r92_local.g: the fixed word has order DATA.word_order (default 47) instead of 47, and words run over all generators.
# Input: DATA := rec(gens := [...], primes := [...], out := "file")   (row convention, N-coordinates, integer matrices).
# For each prime p: composition factors of N/pN (dimension, degree of splitting field, multiplicity) and all maximal
# submodules X; each gives the sublattice X + pN, written as a row basis in Hermite normal form.
JsonMat := function(M) return ReplacedString(ReplacedString(String(M), " ", ""), "\n", ""); end;
RunLocal := function(DATA)
  local WO, letters, qlet, n, first, words, w47, ev, q, qm, trs, p, Fp, one, mats, module, cf, cfd, subs, i, sub, gen, C, soc;
  n := Length(DATA.gens[1]);
  if IsBound(DATA.word_order) then WO := DATA.word_order; else WO := 47; fi;
  PrintTo(DATA.out, "[");
  first := true;
  for p in DATA.primes do
    Fp := GF(p); one := One(Fp);
    mats := List(DATA.gens, X -> X * one);
    module := GModuleByMats(mats, Fp);
    cf := MTX.CollectedFactors(module);
    cfd := List(cf, c -> [MTX.Dimension(c[1]), MTX.DegreeSplittingField(c[1]), c[2]]);
    subs := MTX.BasesMaximalSubmodules(module);
    # a fixed word of order 47 (first in a deterministic enumeration; basis independent)
    letters := Concatenation(mats, List(mats, Inverse));
    words := Concatenation(List([1..5], l -> Tuples([1..Length(letters)], l)));
    w47 := First(words, function(w) local X; X := Product(List(w, i -> letters[i])); return X <> X^0 and X^WO = X^0; end);
    if w47 = fail then Error("no word of order ", WO); fi;
    soc := Length(MTX.BasisSocle(module));
    if not first then AppendTo(DATA.out, ","); fi; first := false;
    AppendTo(DATA.out, "{\"p\":", p, ",\"factors\":", JsonMat(cfd), ",\"socle\":", soc, ",\"subs\":[");
    for i in [1..Length(subs)] do
      sub := subs[i];
      q := MTX.InducedActionFactorModule(module, sub);
      qm := MTX.Generators(q);
      qlet := Concatenation(qm, List(qm, Inverse));
      ev := Product(List(w47, i -> qlet[i]));
      trs := List([ev, ev^5, qm[1]*qm[2], qm[1]*qm[2]^2, qm[1]^2*qm[2], (qm[1]*qm[2])^2*qm[2]], w -> IntFFE(TraceMat(w)));
      if Length(sub) > 0 then gen := List(sub, r -> List(r, IntFFE)); else gen := []; fi;
      C := Concatenation(gen, p * IdentityMat(n));
      C := HermiteNormalFormIntegerMat(C){[1..n]};
      if i > 1 then AppendTo(DATA.out, ","); fi;
      AppendTo(DATA.out, "{\"codim\":", n - Length(sub), ",\"head\":", JsonMat(trs), ",\"basis\":", JsonMat(C), "}");
    od;
    AppendTo(DATA.out, "]}");
  od;
  AppendTo(DATA.out, "]\n");
end;
RunLocal(DATA);
QUIT;
