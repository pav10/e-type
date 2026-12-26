LoadPackage("ctbllib");;
info84:=function(e)
 local X,T,c,gal,ker,V,ords,cs,i,j,q,fd,v,d,o,deg,sz,quo,S,L,nb,ok,k,I,y,U;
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
    if Sum(sz{S})=8*k then
       I:=Difference(S,ker);
       AddSet(U,Set(List(I,i->[quo[i],X[i]])));
       if ForAll(I,i->quo[i]=2 and X[i]=-12) then
          L:=Filtered(Positions(quo,6),j->PowerMap(T,3,j) in I);
          y:=Sum(sz{L})/k;
          Add(ok,[S,nb,y]);
       fi;
    fi;
 od;
 return [e,ok,U];
end;;
for e in ENT do Print("@@",info84(e),"\n");od;
Print("DONE\n");QUIT;
