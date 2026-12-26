LoadPackage("ctbllib");;
t:=CharacterTable("2.L2(13)");;o:=OrdersClassRepresentatives(t);;
Print("class orders ",o,"\n");
for j in [1..Length(Irr(t))] do
c:=Irr(t)[j];;
Print(j," degree ",c[1]," indicator ",Indicator(t,[c],2)[1]," invariants ",(c[1]+6*Sum(Positions(o,13),k->c[k]))/13," conductor ",Conductor(c),"\n");
if c[1]=6 or c[1]=12 and c[2]<0 then Print(c,"\n");fi;
od;
QUIT;
