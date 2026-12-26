LoadPackage("ctbllib");;
t:=CharacterTable("2.L2(17)");;
o:=OrdersClassRepresentatives(t);; u:=Positions(o,17);;
Print("class orders ",o,"\n");
for j in [1..Length(Irr(t))] do
 c:=Irr(t)[j];;
 if c[Position(o,2)] = -c[1] then
   Print(j," degree ",c[1]," indicator ",Indicator(t,[c],2)[1],
         " invariants ",(c[1]+8*Sum(u,k->c[k]))/17," conductor ",Conductor(c),"\n");
 fi;
od;
QUIT;
