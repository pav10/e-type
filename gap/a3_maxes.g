# Route A, step A3/A4 refinement: restriction to subgroups.
# For a surviving (G, chi) the component lemma (scripts/a4_screen.py) may be applied to any H <= G, since H <= Aut(L).
# For every maximal subgroup H with a library table (Maxes(t)), recursively to depth DEPTH, chi|_H is decomposed and the
# glue exponent of every union S of Galois orbits of constituents is computed (gap/a3_cexp.g).  Output lines
#   SUB|G-name|chi-spec|path|H-name|ncons|mask:rank:c,...
# The Python side (scripts/a4_screen.py --maxes) applies gamma_r^2 < 64.8/c^2.
LoadPackage("ctbllib");
Read("/home/user/e-type/gap/a3_cexp.g");
if not IsBound(DEPTH) then DEPTH := 2; fi;
if not IsBound(MAXSUB) then MAXSUB := 12; fi;       # skip H if chi|_H has more than MAXSUB Galois orbits of constituents
OS := OutputTextFile(OUT, true); SetPrintFormattingStatus(OS, false);

GaloisOrbitsOf := function(tH, idx)
  local irr, done, orbs, i, cd, mates, o;
  irr := Irr(tH); done := []; orbs := [];
  for i in idx do
    if i in done then continue; fi;
    cd := Conductor(ValuesOfClassFunction(irr[i]));
    mates := Set(Filtered([1..cd], k -> Gcd(k, cd) = 1), k -> List(ValuesOfClassFunction(irr[i]), x -> GaloisCyc(x, k)));
    o := Filtered(idx, j -> ValuesOfClassFunction(irr[j]) in mates);
    UniteSet(done, o); Add(orbs, o);
  od;
  return orbs;
end;

ScreenSub := function(gname, spec, path, tH, chiH, depth)
  local irr, mult, idx, orbs, cons, which, D, msk, bits, rk, mx, h, nm, tM, fus, chiM, line, best, k, c, ncl, subs;
  irr := Irr(tH);
  mult := List(irr, x -> ScalarProduct(tH, x, chiH));
  idx := Filtered([1..Length(irr)], i -> mult[i] <> 0);
  orbs := GaloisOrbitsOf(tH, idx);
  if Length(orbs) > 1 and Length(orbs) <= MAXSUB then
    cons := Concatenation(orbs);
    which := Concatenation(List([1..Length(orbs)], j -> List(orbs[j], h -> j)));
    D := GlueSetup(tH, cons);
    line := Concatenation("SUB|", gname, "|", spec, "|", path, "|", Identifier(tH), "|", String(Length(orbs)), "|");
    AppendTo(OS, line);
    for msk in [1..2^Length(orbs) - 2] do
      bits := List([1..Length(orbs)], j -> QuoInt(msk, 2^(j-1)) mod 2 = 1);
      rk := Sum(Filtered([1..Length(orbs)], j -> bits[j]), j -> Sum(orbs[j], h -> mult[h] * irr[h][1]));
      if rk > 32 then continue; fi;                   # S, S^c have the same c; gamma_r increases with r, so the side of rank <= 32 decides
      AppendTo(OS, msk, ":", rk, ":", GlueExpS(D, List(which, j -> bits[j])), ",");
    od;
    AppendTo(OS, "\n");
  fi;
  if depth >= DEPTH then return; fi;
  subs := [];
  if HasMaxes(tH) then subs := ShallowCopy(Maxes(tH)); fi;
  for nm in NamesOfFusionSources(tH) do if not nm in subs then Add(subs, nm); fi; od;
  for nm in subs do
    tM := CharacterTable(nm);
    if tM = fail or Size(tM) >= Size(tH) or Size(tH) mod Size(tM) <> 0 then continue; fi;
    fus := GetFusionMap(tM, tH);
    if fus = fail or Length(fus) <> NrConjugacyClasses(tM) then continue; fi;
    chiM := chiH{fus};
    ScreenSub(gname, spec, Concatenation(path, "/", nm), tM, ClassFunction(tM, chiM), depth + 1);
  od;
end;

# cyclic subgroups <g> for every class of G (fusion from power maps; no library table needed)
ScreenCyclic := function(gname, t, chi)
  local ords, c, k, tC, fus, j, seen;
  ords := OrdersClassRepresentatives(t); seen := [];
  for c in [2..Length(ords)] do
    k := ords[c];
    tC := CharacterTable("Cyclic", k);
    # classes of CharacterTable("Cyclic", k) are g^0, g^1, ..., g^(k-1) (checked below on the character values)
    Assert(0, ForAll([0..k-1], j -> Irr(tC)[2][j+1] = E(k)^j or Irr(tC)[2][j+1] = E(k)^(-j)) or k <= 2);
    fus := List([0..k-1], j -> PowerMap(t, j, c));
    fus[1] := 1;
    if fus in seen then continue; fi; Add(seen, fus);
    ScreenSub(gname, "", Concatenation("<", String(c), ">"), tC, ClassFunction(tC, chi{fus}), DEPTH);
  od;
end;
