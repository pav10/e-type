LoadPackage("ctbllib");
Read("/home/user/e-type/gap/a5_mod5.g");
OS := OutputTextFile("/tmp/claude-0/s/163932664219/scratchpad/a3/qsub.txt", false); SetPrintFormattingStatus(OS, false);
Read("research/rank84-rank96/routeA/a5_left.g");
# central product of 2.A x 2.B (x optional third factor): factor of the direct product by <(z,z)>
CPdata := function(names)
  local tabs, D, cz, z1, z2, pos, F, fac;
  tabs := List(names, CharacterTable); D := Iterated(tabs, CharacterTableDirectProduct);
  # (z,z,1..): the class of D whose projections are the central involutions of the first two factors
  pos := First([1..NrConjugacyClasses(D)], i -> ForAll(Irr(D), x -> x[i] = x[1] or x[i] = -x[1]) and i <> 1 and
            ForAll(Irr(D), x -> (x[i] = x[1]) =
               (List(Irr(tabs[1]), y -> y)[1][1] = 1 and true)) = false);
  return D;
end;
DPCP := function(n1, n2, extra)
  local t1, t2, D, i, zpos, F, fac, z1, z2, irr;
  t1 := CharacterTable(n1); t2 := CharacterTable(n2);
  D := CharacterTableDirectProduct(t1, t2);
  if extra <> fail then D := CharacterTableDirectProduct(D, CharacterTable(extra)); fi;
  # diagonal central element: the class where every irreducible takes value deg * (eps1 * eps2), eps_i = central sign
  irr := Irr(D);
  zpos := Filtered([2..NrConjugacyClasses(D)], i -> SizesConjugacyClasses(D)[i] = 1 and
            ForAll(irr, x -> x[i] = x[1] or x[i] = -x[1]));
  return [D, zpos];
end;
FAMQ := [
 ["2^(1+6)_-.U4(2).2", "2^(1+6)_-.2^4.A5"], ["(3x2^(1+6)_-.U4(2)).2", "2^(1+6)_-.2^4.A5"],
 ["3x2^(1+6)_-.U4(2)", "2^(1+6)_-.2^4.A5"], ["2^1+6.u4q2", "2^(1+6)_-.2^4.A5"],
 ["2^(4+6):(A5x3):2", "2^(4+6):(A5x3)"], ["3^4.A6.D8", "3^4:A6"], ["(3xU4(2)):2", "U4(2)"], ["2x2.M12", "2.M12"],
 ["2.(A6xA6).2^2", "CP:2.A6:2.A6"], ["(D10x2.(A5xA5).2).2", "CP:2.A5:2.A5"] ];
for x in LEFT do
  fam := First(FAMQ, y -> y[1] = x[2]);
  if fam = fail then continue; fi;
  t := CharacterTable(x[2]); irr := Irr(t); chi := 0 * irr[1];
  for c in x[3] do
    cd := Conductor(ValuesOfClassFunction(irr[c[1]]));
    mates := Set(Filtered([1..cd], k -> Gcd(k, cd) = 1), k -> List(ValuesOfClassFunction(irr[c[1]]), y -> GaloisCyc(y, k)));
    chi := chi + c[2] * Sum(Filtered(irr, y -> ValuesOfClassFunction(y) in mates));
  od;
  if fam[2]{[1..3]} <> "CP:" then
    tH := CharacterTable(fam[2]); maps := PossibleClassFusions(tH, t); r := QAll(tH, t, chi, maps);
  else
    sp := SplitString(fam[2], ":"); dd := DPCP(sp[2], sp[3], fail); D := dd[1];
    r := [true, "no diagonal centre found"];
    for zp in dd[2] do
      F := CharacterTableFactorGroup(D, [1, zp]); fac := GetFusionMap(D, F);
      maps := List(PossibleClassFusions(F, t), f -> f{fac});
      if maps <> [] then r := QAll(D, t, chi, maps); if r[1] then break; fi; fi;
    od;
  fi;
  AppendTo(OS, "QS|", x[1], "|", x[2], "|", fam[2], "|", r[1], "|", r[2], "\n");
od;
CloseStream(OS); QUIT;
