LoadPackage("ctbllib");;
t:=CharacterTable("2.L2(17)");;ord:=OrdersClassRepresentatives(t);;ind:=Indicator(t,2);;
Print(ord,"\n");
for i in [1..Length(Irr(t))] do
 f:=Irr(t)[i];
 if f[2]=-f[1] then Print(i," ",Conductor(f)," ",ind[i]," ",ValuesOfClassFunction(f),"\n");fi;
od;
QUIT;
