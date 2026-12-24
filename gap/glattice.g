# G-lattice of a rational irreducible representation, from a permutation module.
#   BuildLattice(G, d, e, pick, file):  chi = the pick-th irreducible character of G (up to Galois conjugacy) of degree d
#   with character field of degree e.  Finds a subgroup H with <1_H^G, chi> = m (m = 2 if the indicator is -1, else 1),
#   projects Z[G/H] with the central idempotent of the Galois orbit of chi, and writes to `file` (JSON):
#   Gram matrix of the standard form on a Z-basis of the image M, the generators of G on M, and the action of a class
#   sum generating the character field (times a denominator).
LoadPackage("ctbllib");
JsonMat := function(M) return ReplacedString(ReplacedString(String(M), " ", ""), "\n", ""); end;
BuildLattice := function(G, d, e, pick, file)
  local tbl, irr, ind, cands, seen, chi, c, m, orb, chiQ, subs, H, best, f, U, V, tr, N, hom, P, gens, vals, v, j, h, t, E, B,
        act, mats, K, cl, om, Z, zrow, g, den, s, i, x, k, row, pos, n, bestidx, more, W;
  tbl := CharacterTable(G); irr := Irr(tbl); ind := Indicator(tbl, 2);
  cands := []; seen := [];
  for i in [1..Length(irr)] do
    c := irr[i];
    if c[1] = d and Dimension(Field(Rationals, ValuesOfClassFunction(c))) = e and Size(KernelOfCharacter(c)) = 1 then
      orb := Set(List(PrimeResidues(Conductor(c)), k -> ValuesOfClassFunction(GaloisCyc(c, k))));
      if not orb in seen then Add(seen, orb); Add(cands, i); fi;
    fi;
  od;
  Print("# faithful characters of degree ", d, ", field degree ", e, " up to Galois: ", cands, "\n");
  if pick > Length(cands) then return fail; fi;
  chi := irr[cands[pick]];
  if ind[cands[pick]] = -1 then m := 2; else m := 1; fi;
  orb := Set(List(PrimeResidues(Conductor(chi)), k -> GaloisCyc(chi, k)));
  chiQ := Sum(orb); n := m * d * e;
  # subgroups: maximal subgroups to depth 3, Sylow subgroups and their normalisers, cyclic subgroups
  subs := [G]; more := [G];
  for k in [1..3] do
    more := Concatenation(List(more, function(U) if Size(U) > 1 then return MaximalSubgroupClassReps(U); else return []; fi; end));
    if Length(more) > 400 then more := more{[1..400]}; fi;
    Append(subs, more);
  od;
  for x in Set(Factors(Size(G))) do U := SylowSubgroup(G, x); Add(subs, U); Add(subs, Normalizer(G, U)); od;
  for c in ConjugacyClasses(G) do Add(subs, Subgroup(G, [Representative(c)])); od;
  best := fail; bestidx := infinity;
  for H in subs do
    if Index(G, H) < bestidx and Index(G, H) >= n then
      f := Sum(ConjugacyClasses(H), cc -> Size(cc) * (Representative(cc) ^ chi)) / Size(H);
      if f = m then best := H; bestidx := Index(G, H); fi;
    fi;
  od;
  if best = fail then Print("# no subgroup with fixed space of dimension ", m, "\n"); return fail; fi;
  H := best; N := Index(G, H);
  Print("# H of order ", Size(H), ", index ", N, "\n");
  tr := RightTransversal(G, H);
  hom := ActionHomomorphism(G, tr, OnRight); gens := GeneratorsOfGroup(G);
  # e . (coset H): coefficient at the coset j is  sum over g with (coset H)^g = j of chiQ(g)   (chiQ is rational valued)
  v := List([1..N], j -> 0); cl := ConjugacyClasses(tbl); pos := 1 ^ Image(hom, One(G));
  pos := PositionCanonical(tr, One(G));
  for i in [1..Length(cl)] do
    if chiQ[i] <> 0 then
      for g in ConjugacyClass(Image(hom), Image(hom, Representative(cl[i]))) do j := pos ^ g; v[j] := v[j] + chiQ[i]; od;
    fi;
  od;
  # rows of E: images of all cosets (permute v by the transversal elements)
  E := List([1..N], j -> Permuted(v, Image(hom, tr[j])));
  E := Filtered(E, r -> not IsZero(r));
  B := BaseIntMat(E * Lcm(List(Flat(E), DenominatorRat)));
  B := LLLReducedBasis(B).basis;
  if Length(B) <> n then Print("# image has rank ", Length(B), ", expected ", n, "\n"); return fail; fi;
  act := function(p) return List(B, r -> SolutionMat(B, Permuted(r, p))); end;
  mats := List(gens, g -> act(Image(hom, g)));
  # class sum generating the field
  K := fail;
  for cl in ConjugacyClasses(G) do
    om := Size(cl) * (Representative(cl) ^ chi) / chi[1];
    if Dimension(Field(Rationals, [om])) = Dimension(Field(Rationals, ValuesOfClassFunction(chi))) and (K = fail or Size(cl) < Size(K)) then K := cl; fi;
  od;
  Z := NullMat(n, n);
  if e > 1 then
    W := NullMat(n, N);
    for g in ConjugacyClass(Image(hom), Image(hom, Representative(K))) do W := W + List(B, r -> Permuted(r, g)); od;
    Z := List(W, r -> SolutionMat(B, r));
  fi;
  PrintTo(file, "{\"rank\":", n, ",\"m\":", m, ",\"index\":", N, ",\"gram\":", JsonMat(B * TransposedMat(B)), ",\"gens\":", JsonMat(mats), ",\"Z\":", JsonMat(Z), "}\n");
  Print("# written ", file, ": rank ", n, "\n");
  return true;
end;
