# Rank 84: fixed-space dimensions of elements of prime order in the irreducible characters of degree 42 of SL2(43)
# (generic character table).  Used in results/aut_types84.md, section 6 (remark on SL2(43)).
# usage: gap -q < gap/r84_sl2_43_types.g (output reformatted one character per line in results/r84_sl2_43_types.txt)
t := CharacterTable("SL", 2, 43);; Print("SL2(43), order ", Size(t), " = ", FactorsInt(Size(t)), "\n");
ords := OrdersClassRepresentatives(t);;
cen := First([1..Length(ords)], j -> ords[j] = 2);;
for chi in Irr(t) do if chi[1] = 42 then
  f := Field(Rationals, List(chi));;
  Print("degree 42: character field degree ", Dimension(f), ", indicator ", Indicator(t, [chi], 2)[1], ", faithful ", chi[cen] = -42, "; fixed dim:");
  for q in [2, 3, 4, 7, 11, 43] do
    i := First([1..Length(ords)], j -> ords[j] = q);
    s := 0;; for k in [0..q-1] do pos := 1;; if k > 0 then pos := PowerMap(t, k)[i]; fi; s := s + chi[pos]; od;
    Print(" order ", q, ": ", s / q, ";");
  od; Print("\n");
fi; od;
for chi in Irr(t) do if chi[1] in [21, 22, 43, 44] then
  f := Field(Rationals, List(chi));;
  Print("degree ", chi[1], ": character field degree ", Dimension(f), ", conductor ", Conductor(f), ", indicator ", Indicator(t, [chi], 2)[1], ", faithful ", chi[cen] = -chi[1], "; fixed dim:");
  for q in [2, 3, 4, 7, 11, 43] do
    i := First([1..Length(ords)], j -> ords[j] = q);
    s := 0;; for k in [0..q-1] do pos := 1;; if k > 0 then pos := PowerMap(t, k)[i]; fi; s := s + chi[pos]; od;
    Print(" order ", q, ": ", s / q, ";");
  od; Print("\n");
fi; od;
