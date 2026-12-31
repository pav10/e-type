OUT := "/tmp/claude-0/s/163932664219/scratchpad/a3/fus.txt"; PrintTo(OUT, ""); DEPTH := 0;
Read("/home/user/e-type/gap/a5_iso.g");
Read("/tmp/claude-0/s/163932664219/scratchpad/a3/left.g");
# central product 2.A x 2.B / diagonal centre
CP := function(n1, n2)
  local t1, t2, d, z, pos;
  t1 := CharacterTable(n1); t2 := CharacterTable(n2); d := CharacterTableDirectProduct(t1, t2);
  # class of (z, z): z = class 2 in both (central involution of 2.A has class position 2 in the library tables)
  pos := First([1..NrConjugacyClasses(d)], i -> ClassPositionsOfCentre(d) <> [] and i in ClassPositionsOfCentre(d) and i <> 1
            and ForAll(Irr(d), x -> x[i] = x[1] or x[i] = -x[1]) and
            ForAll(Irr(d), x -> (x[i] = x[1]) = ((x[ClassPositionsOfCentre(d)[2]] = x[1]) = (x[ClassPositionsOfCentre(d)[3]] = x[1]))));
  return CharacterTableFactorGroup(d, [1, pos]);
end;
FAM := [
 ["(3x2.U4(2)):2", ["2.U4(2)"]], ["2x2.U4(2).2", ["2.U4(2)"]], ["2.U4(2).2", ["2.U4(2)"]], ["2.(A4xU4(2))", ["2.U4(2)"]],
 ["2.M12.2", ["2.M12"]], ["2x2.M12", ["2.M12"]], ["Isoclinic(2.M12.2)", ["2.M12"]], ["2.M12", ["2.M12"]],
 ["(3xU4(2)):2", ["U4(2)"]], ["2^(4+6):(A5x3):2", ["2^(4+6):(A5x3)"]], ["3^4.A6.D8", ["3^4:A6"]],
 ["(3x2^(1+6)_-.U4(2)).2", ["2^(1+6)_-.2^4.A5"]], ["3x2^(1+6)_-.U4(2)", ["2^(1+6)_-.2^4.A5"]],
 ["2^(1+6)_-.U4(2).2", ["2^(1+6)_-.2^4.A5"]], ["2^1+6.u4q2", ["2^(1+6)_-.2^4.A5"]],
 ["(D10x2.(A5xA5).2).2", ["2.(A5xA5).2", "CP:2.A5:2.A5"]], ["2.(A6xA6).2^2", ["CP:2.A6:2.A6", "2.A6"]] ];
for x in LEFT do
  fam := First(FAM, y -> y[1] = x[2]);
  if fam = fail then continue; fi;
  t := CharacterTable(x[2]); irr := Irr(t); chi := 0 * irr[1];
  for c in x[3] do
    cd := Conductor(ValuesOfClassFunction(irr[c[1]]));
    mates := Set(Filtered([1..cd], k -> Gcd(k, cd) = 1), k -> List(ValuesOfClassFunction(irr[c[1]]), y -> GaloisCyc(y, k)));
    chi := chi + c[2] * Sum(Filtered(irr, y -> ValuesOfClassFunction(y) in mates));
  od;
  AppendTo(OS, "BEGIN|", x[1], "\n");
  IsoScreen(x[1], "G", t, chi);
  for hn in fam[2] do
    if hn{[1..3]} = "CP:" then sp := SplitString(hn, ":"); tH := CP(sp[2], sp[3]); else tH := CharacterTable(hn); fi;
    if Size(tH) < Size(t) then IsoFus(x[1], t, chi, tH, hn); fi;
  od;
  AppendTo(OS, "END|", x[1], "\n");
od;
CloseStream(OS); QUIT;
