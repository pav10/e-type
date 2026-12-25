# r64g: all G-lattices up to scaling at a prime p, for an absolutely irreducible QG-module with End = Q (row convention).
# Input DATA := rec(gens := [...integer matrices on L = Z^n...], primes := [...], out := file, maxlat := 2000).
# For each p: breadth-first search over maximal G-sublattices Y (X > Y > pX), each normalised as Y <= L, Y not <= pL
# (scaling by p), deduplicated by Hermite normal form.  Since End_G(V) = Q, two lattices are isomorphic iff they differ by a
# scalar; the list is therefore the complete set of local classes at p (each with index a power of p in L).
# Optional DATA.pis := [[p, [Pi_1, ...]], ...]: endomorphisms (row convention, commuting with G) by which a lattice is
# divided whenever possible (Y <= L*Pi -> Y*Pi^-1), for End = F > Q: Pi generating the primes of F over p.  DATA.cen: central
# matrices; each lattice is tested for stability under them (stable = O_F-module if cen generate O_F).
# Output (JSON): [{"p":p, "factors":[[dim, deg, mult],..], "lattices":[HNF row bases]}...]
JsonMat := function(M) return ReplacedString(ReplacedString(String(M), " ", ""), "\n", ""); end;
LocalClasses := function(gens, p, maxlat, pis, cen)
  local n, Pi, ch, stab, one, todo, seen, X, Xi, mats, module, subs, sub, Y, B, found, k, cf;
  n := Length(gens[1]); one := One(GF(p));
  cf := MTX.CollectedFactors(GModuleByMats(List(gens, g -> g * one), GF(p)));
  cf := List(cf, c -> [MTX.Dimension(c[1]), MTX.DegreeSplittingField(c[1]), c[2]]);
  seen := [IdentityMat(n)]; todo := [IdentityMat(n)];
  while Length(todo) > 0 and Length(seen) < maxlat do
    X := Remove(todo, 1); Xi := X^-1;
    mats := List(gens, g -> X * g * Xi);
    if ForAny(mats, M -> ForAny(Flat(M), x -> not IsInt(x))) then Error("not invariant"); fi;
    module := GModuleByMats(List(mats, M -> M * one), GF(p));
    subs := MTX.BasesMaximalSubmodules(module);
    for sub in subs do
      if Length(sub) > 0 then B := Concatenation(List(sub, r -> List(r, IntFFE)), p * IdentityMat(n));
      else B := p * IdentityMat(n); fi;
      Y := HermiteNormalFormIntegerMat(B * X){[1..n]};
      while ForAll(Flat(Y), x -> x mod p = 0) do Y := Y / p; od;
      ch := true;
      while ch do
        ch := false;
        for Pi in pis do
          if ForAll(Flat(Y * Pi^-1), IsInt) then Y := HermiteNormalFormIntegerMat(Y * Pi^-1); ch := true; fi;
        od;
      od;
      Y := HermiteNormalFormIntegerMat(Y);
      if not Y in seen then Add(seen, Y); Add(todo, Y); fi;
    od;
  od;
  stab := List(seen, Y -> ForAll(cen, Z -> ForAll(Flat(Y * Z * Y^-1), IsInt)));
  return rec(factors := cf, lattices := seen, complete := Length(todo) = 0, stab := stab);
end;
RunAll := function(DATA)
  local first, p, r, i, pis, cen;
  PrintTo(DATA.out, "["); first := true;
  for p in DATA.primes do
    if IsBound(DATA.pis) and ForAny(DATA.pis, x -> x[1] = p) then pis := First(DATA.pis, x -> x[1] = p)[2]; else pis := []; fi;
    if IsBound(DATA.cen) then cen := DATA.cen; else cen := []; fi;
    r := LocalClasses(DATA.gens, p, DATA.maxlat, pis, cen);
    Print("# p = ", p, ": factors ", r.factors, ", ", Length(r.lattices), " local classes, complete ", r.complete, ", O_F-stable ", Number(r.stab, x -> x), "\n");
    if not first then AppendTo(DATA.out, ","); fi; first := false;
    AppendTo(DATA.out, "{\"p\":", p, ",\"factors\":", JsonMat(r.factors), ",\"complete\":", r.complete, ",\"stable\":", JsonMat(r.stab), ",\"lattices\":[");
    for i in [1..Length(r.lattices)] do
      if i > 1 then AppendTo(DATA.out, ","); fi;
      AppendTo(DATA.out, JsonMat(r.lattices[i]));
    od;
    AppendTo(DATA.out, "]}");
  od;
  AppendTo(DATA.out, "]\n");
end;
RunAll(DATA);
QUIT;
