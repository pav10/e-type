LoadPackage("ctbllib");;
t:=CharacterTable("U3(3).2");;
Print(List(Irr(t),x->[x[1],Conductor(x)]),"\n");
for r in [["3xU3(3).2",28],["3.G2(3)M2",44],["S4xU3(3).2",44],["2^2.(U3(3).2xS4)",93]] do
  x:=Irr(CharacterTable(r[1]))[r[2]];
  Print(r," ",x[1]," ",Conductor(x),"\n");
od;
QUIT;
