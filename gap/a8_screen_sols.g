# Route A, A8: component screen (A3 glue exponents) of enumerated characters; SOLS/SOLNAMES from scripts/a8_fastenum.py output.
# Route A, step A3 (research/rank84-rank96/PLAN_nonEtype.md).
# For every library table of order in [OMIN, 10^13]: all FAITHFUL rational characters chi of degree 64 that are sums of
# rational irreducible characters, whose elements of prime order q have fixed-space dimensions allowed for the
# extremal 5-modular lattice (5; 32; 18, 18) (results/aut_types64.md):
#   q in {2,3,5,7,11,17};  2: d in {0} u [26..38];  3: d in {0} u [16..32];  5: d in {0,8,12,16,20};  7: d = 4;  11: d = 4;  17: d = 0.
# Rational irreducible characters: Galois orbit sums psi of Irr times the Schur index m; m is only bounded:
# lo <= m (lo = 2 if indicator -1) and m | g (g = gcd over cyclic subgroups of <chi|C, 1>).  Multiplicities are enumerated
# in steps of lo (a superset of the true list; flagged "m unproved" when lo < g).
# Output per surviving chi: constituents (orbit rep index, chi(1), orbit length, multiplicity b in V, lo, g) and, for every
# prime p | |G|, the p-block number and defect of each constituent.  Read by scripts/a4_screen.py.
LoadPackage("ctbllib");
Read("/home/user/e-type/gap/a3_cexp.g");
N := 64;
if not IsBound(OMIN) then OMIN := 1000; fi;
if not IsBound(OUT) then OUT := "/tmp/claude-0/s/163932664219/scratchpad/a3/chars64.txt"; fi;
if not IsBound(CAP) then CAP := 200000; fi;
if not IsBound(NODECAP) then NODECAP := 3*10^6; fi;
ALLOWED := rec(2 := Concatenation([0], [26..38]), 3 := Concatenation([0], [16..32]), 5 := [0,8,12,16,20],
               7 := [4], 11 := [4], 17 := [0]);
if not IsBound(START) then PrintTo(OUT, ""); fi;
OS := OutputTextFile(OUT, true); SetPrintFormattingStatus(OS, false);
names := TABS;
cnt := 0;
for t in names do
  nm := Identifier(t);
  if not ForAll(Set(Factors(Size(t))), q -> q in [2,3,5,7,11,17]) then continue; fi;   # faithful: every prime is an element order
  cnt := cnt + 1; t0 := Runtime(); Print("@ ", nm, "\n");
  irr := Irr(t); ords := OrdersClassRepresentatives(t); ind := Indicator(t, 2);
  # Galois orbits
  done := []; orb := [];
  for i in [1..Length(irr)] do
    if i in done then continue; fi;
    cd := Conductor(ValuesOfClassFunction(irr[i]));
    mates := Set(Filtered([1..cd], k -> Gcd(k, cd) = 1), k -> List(ValuesOfClassFunction(irr[i]), x -> GaloisCyc(x, k)));
    o := Filtered([1..Length(irr)], j -> ValuesOfClassFunction(irr[j]) in mates);
    UniteSet(done, o);
    psi := Sum(irr{o});
    if psi[1] > N then continue; fi;
    g := 0;
    for c in [1..Length(ords)] do g := Gcd(g, Sum([1..ords[c]], k -> irr[i][PowerMap(t, k, c)]) / ords[c]); od;
    if ind[i] = -1 then lo := 2; else lo := 1; fi;
    if lo * psi[1] > N then continue; fi;
    Add(orb, rec(rep := i, o := o, psi := psi, lo := lo, g := g, deg := lo * psi[1]));
  od;
  # prime-order classes
  pcl := Filtered([2..Length(ords)], c -> IsPrimeInt(ords[c]));
  # fixed-space dimension of each constituent (one copy, deg = lo*psi(1)) for every prime-order class: monotone in the DFS
  MAXF := rec(2 := 38, 3 := 32, 5 := 20, 7 := 4, 11 := 4, 17 := 0);
  for x in orb do x.fix := List(pcl, c -> x.lo * (x.psi[1] + (ords[c] - 1) * x.psi[c]) / ords[c]);
                  x.ker := Set(ClassPositionsOfKernel(x.psi)); od;
  allw := List(pcl, c -> ALLOWED.(ords[c]));
  mx := List(pcl, c -> MAXF.(ords[c]));
  orb := Filtered(orb, x -> ForAll([1..Length(pcl)], j -> x.fix[j] <= mx[j]));
  # enumerate b_i (in units of lo) with sum b_i deg_i = N, partial fixed dims <= max allowed
  sols := []; trunc := false; nodes := 0;
  SortBy(orb, x -> -x.deg);
  rec_enum := function(k, rem, acc, fx)
    local b, f2;
    if trunc then return; fi;
    nodes := nodes + 1; if nodes > NODECAP then trunc := true; return; fi;
    if rem = 0 then
      if not ForAll([1..Length(pcl)], j -> fx[j] in allw[j]) then return; fi;
      if Length(Intersection(List(Filtered([1..Length(orb)], k -> acc[k] > 0), k -> orb[k].ker))) > 1 then return; fi;
      Add(sols, ShallowCopy(acc));
      if Length(sols) > CAP then trunc := true; fi;
      return;
    fi;
    if k > Length(orb) then return; fi;
    f2 := fx;
    for b in [0..QuoInt(rem, orb[k].deg)] do
      if b > 0 then f2 := f2 + orb[k].fix; if ForAny([1..Length(mx)], j -> f2[j] > mx[j]) then break; fi; fi;
      acc[k] := b; rec_enum(k + 1, rem - b * orb[k].deg, acc, f2);
    od;
    acc[k] := 0;
  end;
  sols := []; trunc := false;
  for sl in SOLS[Position(SOLNAMES, nm)] do
    acc := List(orb, x -> 0);
    for pr in sl do k := PositionProperty(orb, x -> x.rep = pr[1]); if k = fail then Error("rep ", pr[1], " not in orb"); fi; acc[k] := pr[2]; od;
    Add(sols, acc);
  od;
  nout := 0;
  for s in sols do
    chi := Sum([1..Length(orb)], k -> s[k] * orb[k].lo * orb[k].psi);
    if ClassPositionsOfKernel(chi) <> [1] then continue; fi;
    ok := true;
    for c in pcl do
      q := ords[c]; d := (chi[1] + (q - 1) * chi[c]) / q;
      if not d in ALLOWED.(q) then ok := false; break; fi;
    od;
    if not ok then continue; fi;
    nout := nout + 1;
    AppendTo(OS, "CHI|", nm, "|", Size(t), "|");
    for k in Filtered([1..Length(orb)], k -> s[k] > 0) do
      AppendTo(OS, orb[k].rep, ",", irr[orb[k].rep][1], ",", Length(orb[k].o), ",", s[k] * orb[k].lo, ",", orb[k].lo, ",", orb[k].g, ";");
    od;
    AppendTo(OS, "|");
    for p in Set(Factors(Size(t))) do
      bl := PrimeBlocks(t, p);
      AppendTo(OS, p, ":");
      for k in Filtered([1..Length(orb)], k -> s[k] > 0) do
        AppendTo(OS, bl.block[orb[k].rep], "/", bl.defect[bl.block[orb[k].rep]], ",");
      od;
      AppendTo(OS, ";");
    od;
    # glue exponents for every union S of rational constituents (complex constituents of each rational one kept together)
    ks := Filtered([1..Length(orb)], k -> s[k] > 0);
    cons := Concatenation(List(ks, k -> orb[k].o));
    which := Concatenation(List([1..Length(ks)], j -> List(orb[ks[j]].o, h -> j)));
    D := GlueSetup(t, cons);
    AppendTo(OS, "|SUBS ");
    for msk in [1..2^Length(ks) - 2] do
      bits := List([1..Length(ks)], j -> QuoInt(msk, 2^(j-1)) mod 2 = 1);
      rk := Sum(Filtered([1..Length(ks)], j -> bits[j]), j -> s[ks[j]] * orb[ks[j]].lo * orb[ks[j]].psi[1]);
      AppendTo(OS, msk, ":", rk, ":", GlueExpS(D, List(which, j -> bits[j])), ",");
    od;
    AppendTo(OS, "|BRAUER ", D.brauer, "\n");
  od;
  AppendTo(OS, "TAB|", nm, "|", Size(t), "|orbits ", Length(orb), "|sums ", Length(sols), "|trunc ", trunc, "|out ", nout, "|ms ", Runtime() - t0, "\n");
od;
AppendTo(OS, "DONE ", cnt, "\n");
CloseStream(OS);

