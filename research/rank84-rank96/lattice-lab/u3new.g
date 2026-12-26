LoadPackage("ctbllib");;
for a in [["S4xU3(3).2",44],["2^2.(U3(3).2xS4)",93],["3xU3(3).2",28],["3.G2(3)M2",44]] do
 T:=CharacterTable(a[1]);;x:=Irr(T)[a[2]];;K:=ClassPositionsOfKernel(x);;L:=ClassPositionsOfNormalSubgroups(T);;vs:=SizesConjugacyClasses(T);;
 Print("group ",a," size ",Size(T)," deg ",x[1]," kernel ",Sum(vs{K})," q ",Identifier(T/K),"\n");
 for r in L do
   if IsSubset(K,r) and Sum(vs{r}) in [4,16] then Print("subker ",r," quot ",Identifier(T/r),"\n");fi;
 od;
 T:=T/K;;L:=ClassPositionsOfNormalSubgroups(T);;sz:=SizesConjugacyClasses(T);;
 Print("sizes ",List(L,u->Sum(sz{u})),"\n");
 Print("degrees ",Collected(List(Irr(T),y->y[1])),"\n");
 for r in L do
   if Sum(sz{r}) in [3,6,12096] then Print("normal ",Sum(sz{r})," quotient ",Identifier(T/r),"\n");fi;
 od;
od;
QUIT;
