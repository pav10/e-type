# Route A, A8: export rational orbit data (degree, Schur lower bound, fixed dims on prime-order classes, kernel) for scripts/a8_fastenum.py.
# export rational constituent data for the fast enumerator: per table, orbits (rep, deg, lo, fix per prime-order class, kernel)
LoadPackage("ctbllib");
N := 64;
ALLOWED := rec(2 := Concatenation([0], [26..38]), 3 := Concatenation([0], [16..32]), 5 := [0,8,12,16,20], 7 := [4], 11 := [4], 17 := [0]);
ExportTab := function(t, nm, OS)
  local irr, ords, ind, done, orb, i, cd, mates, o, psi, g, c, lo, pcl, x;
  irr := Irr(t); ords := OrdersClassRepresentatives(t); ind := Indicator(t, 2);
  done := []; orb := [];
  for i in [1..Length(irr)] do
    if i in done then continue; fi;
    cd := Conductor(ValuesOfClassFunction(irr[i]));
    mates := Set(Filtered([1..cd], k -> Gcd(k, cd) = 1), k -> List(ValuesOfClassFunction(irr[i]), x -> GaloisCyc(x, k)));
    o := Filtered([1..Length(irr)], j -> ValuesOfClassFunction(irr[j]) in mates);
    UniteSet(done, o); psi := Sum(irr{o});
    if ind[i] = -1 then lo := 2; else lo := 1; fi;
    if lo * psi[1] > N then continue; fi;
    Add(orb, rec(rep := i, o := o, psi := psi, lo := lo, deg := lo * psi[1]));
  od;
  pcl := Filtered([2..Length(ords)], c -> IsPrimeInt(ords[c]));
  AppendTo(OS, "TAB|", nm, "|", Size(t), "|", List(pcl, c -> ords[c]), "|", List(pcl, c -> ALLOWED.(ords[c])), "|", NrConjugacyClasses(t), "\n");
  for x in orb do
    AppendTo(OS, "ORB|", x.rep, "|", x.deg, "|", x.lo, "|", Length(x.o), "|",
      List(pcl, c -> x.lo * (x.psi[1] + (ords[c] - 1) * x.psi[c]) / ords[c]), "|", ClassPositionsOfKernel(x.psi), "\n");
  od;
end;
