LoadPackage("ctbllib");;
info84:=function(e)
 local X,table,c,gal,ker,V,ords,cs,i,j,q,fd,v,d,ord,deg;
 table:=CharacterTable(e[1]);c:=Irr(table)[e[2]];
 gal:=Set(List(PrimeResidues(Conductor(c)),u->GaloisCyc(c,u)));
 X:=Sum(gal)*e[3];ker:=ClassPositionsOfKernel(X);
 ords:=OrdersClassRepresentatives(table);
 if X[1]<>84 or Size(table)<>e[4]*Sum(SizesConjugacyClasses(table){ker}) then Error("image");fi;
 cs:=[];
 for i in [1..Length(ords)] do
    if i in ker then continue;fi;
    ord:=First(DivisorsInt(ords[i]),d->PowerMap(table,d,i) in ker);
    if ord in [2,3,7,11,43] then
       fd:=(84+(ord-1)*X[i])/ord;
       AddSet(cs,[ord,fd]);
    fi;
 od;
 return [e,cs];
end;;
for e in ENT do
 if e[4] mod 5<>0 and e[4] mod 343<>0 then
   Print("@@",info84(e),"\n");
 fi;
od;
Print("DONE\n");
QUIT;
