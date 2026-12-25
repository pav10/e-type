# Faithful irreducible characters of SL2(47) from GAP's generic character table (PLAN 8.35).
t := CharacterTable("SL", 2, 47);; Print("order ", Size(t), "\n");
irr := Irr(t);; z := First([1..NrConjugacyClasses(t)], i -> OrdersClassRepresentatives(t)[i] = 2);;
u := First([1..NrConjugacyClasses(t)], i -> OrdersClassRepresentatives(t)[i] = 47);;
Print("faithful irreducibles of SL2(47): [degree, conductor, [Q(chi):Q], FS indicator, dim fixed space of an element of order 47]\n");
for chi in irr do if chi[z] <> chi[1] then
  Print([chi[1], Conductor(chi), Dimension(Field(Rationals, chi)), Indicator(t, [chi], 2)[1],
         (chi[1] + Sum([1..46], k -> chi[PowerMap(t, k)[u]])) / 47], "\n"); fi; od;
QUIT;
