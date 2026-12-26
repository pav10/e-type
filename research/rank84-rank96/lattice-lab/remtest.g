LoadPackage("ctbllib");;
info84:=function(e)
 local X,T,c,gal,ker,V,ords,cs,i,j,q,fd,v,d,o,deg,sz,quo,S,L,nb,ok,k,I,y,U,Y,nn,f,uu,comm,school;
 T:=CharacterTable(e[1]);c:=Irr(T)[e[2]];
 gal:=Set(List(PrimeResidues(Conductor(c)),u->GaloisCyc(c,u)));
 X:=Sum(gal)*e[3];ker:=ClassPositionsOfKernel(X);
 sz:=SizesConjugacyClasses(T); k:=Sum(sz{ker});ords:=OrdersClassRepresentatives(T);
 quo:=List([1..Length(ords)],i->First(DivisorsInt(ords[i]),d->PowerMap(T,d,i) in ker));
 if X[1]<>84 or Size(T)<>e[4]*k then Error("image");fi;
 nb:=Sum(sz{Positions(quo,3)})/k;
 ok:=[];U:=[];
 for S in ClassPositionsOfNormalSubgroups(T) do
    if not IsSubset(S,ker) then continue;fi;
    nn:=Sum(sz{S})/k;
    if nn=1 or not IsPrimePowerInt(nn) or nn mod 2<>0 then continue;fi;
    I:=Difference(S,ker);
    Y:=[];
    for q in [3,7] do
       uu:=Sum(sz{Positions(quo,q)})/k;
       f:=Filtered(Positions(quo,2*q),j->PowerMap(T,q,j) in I);
       comm:=Sum(sz{f})/k;
       Add(Y,[uu,comm]);
    od;
    L:=Set(List(I,i->[quo[i],X[i]]));
    AddSet(U,[nn,List(L,x->[x,Sum(sz{Filtered(I,i->[quo[i],X[i]]=x)})/k]),Y]);
 od;
 return [e,U];
end;;
for e in ENT do Print("@@",info84(e),"\n");od;
Print("DONE\n");QUIT;
