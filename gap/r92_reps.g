# Rational representations of dimension 92 of PSL2(47), SL2(47), PGL2(47) without fixed vectors of an element of
# order 47 (PLAN 8.35).  Everything is computed from the groups themselves (no library tables needed):
#  - all irreducible characters: degree, character field (conductor, degree), Frobenius-Schur indicator,
#    dimension of the fixed space of an element of order 47;
#  - Schur index certificates: multiplicity of chi in Ind_H^G(lambda) for subgroups H and rational characters
#    lambda of H that are realisable over Q (all characters of S4 and all linear characters with values +-1):
#    m_Q(chi) divides every such multiplicity.
Cert := function(G, tbl, chis, subs)
  local res, chi, best, H, th, ir, lam, ind, m;
  res := [];
  for chi in chis do
    best := fail;
    for H in subs do
      th := CharacterTable(H);
      # H is S4 or dihedral: every irreducible character of H with rational values is realisable over Q
      ir := Filtered(Irr(th), l -> Conductor(l) = 1);
      for lam in ir do
        ind := InducedClassFunction(lam, G);
        m := ScalarProduct(tbl, ind, chi);
        if m mod 2 = 1 and (best = fail or m < best[1]) then best := [m, StructureDescription(H), lam[1]]; fi;
      od;
    od;
    Add(res, best);
  od;
  return res;
end;

Report := function(nm, G, faithfulOnly)
  local tbl, irr, u, cyc, i, chi, fix, f, ind, out, sub47, maxes, subs, c, z;
  Print("==== ", nm, "  order ", Size(G), "\n");
  tbl := CharacterTable(G); irr := Irr(tbl);
  u := First(ConjugacyClasses(G), c -> Order(Representative(c)) = 47);
  cyc := Subgroup(G, [Representative(u)]);
  z := Centre(G);
  maxes := MaximalSubgroupClassReps(G);
  subs := Filtered(maxes, H -> Size(H) in [24, 48, 96]);
  # add S4 subgroups that are not maximal (in PGL2(47), S4 lies inside PSL2(47))
  if not ForAny(subs, H -> Size(H) = 24) then
    Append(subs, List(Filtered(maxes, H -> Size(H) = Size(G) / 2), K -> First(MaximalSubgroupClassReps(K), H -> Size(H) = 24)));
  fi;
  subs := Filtered(subs, H -> H <> fail);
  Print("subgroups used: ", List(subs, StructureDescription), "\n");
  out := [];
  for i in [1..Length(irr)] do
    chi := irr[i];
    if faithfulOnly and Size(z) > 1 and ForAll(GeneratorsOfGroup(z), g -> g ^ chi = chi[1]) then continue; fi;
    fix := ScalarProduct(RestrictedClassFunction(chi, cyc), TrivialCharacter(cyc));
    f := Conductor(chi);
    ind := Indicator(tbl, [chi], 2)[1];
    Add(out, [i, chi[1], f, Dimension(Field(Rationals, chi)) , ind, fix]);
  od;
  Print("[index, degree, conductor, [Q(chi):Q], FS indicator, dim fixed space of 47-element]\n");
  for c in out do Print(c, "\n"); od;
  # characters without 47-fixed vectors and with degree * field degree <= 92
  c := Filtered(out, r -> r[6] = 0 and r[2] * r[4] <= 92);
  Print("no 47-fixed vectors, deg*[Q(chi):Q] <= 92: ", c, "\n");
  Print("Schur index certificates (odd multiplicity m in Ind_H(lambda), [m, H, deg lambda]):\n");
  Print(List(c, r -> [r[1], r[2], r[3]]), "\n", Cert(G, tbl, List(c, r -> irr[r[1]]), subs), "\n");
  return out;
end;

G := PSL(2, 47);; Report("PSL2(47)", G, false);;
G := PGL(2, 47);; Report("PGL2(47)", G, false);;
# SL2(47): see gap/r92_sl2.g (generic table; the permutation-group computation is too slow)
QUIT;
