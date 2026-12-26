LoadPackage("ctbllib");;
BrauerTest:=function(e)
 local t,i,c,gal,X,br,chi,B,s,m,tau,K,d,j,a,q,w,ords,ng,gs,Frob,dual,x,h,U;
 t:=CharacterTable(e[1]);c:=Irr(t)[e[2]];gal:=Set(List(PrimeResidues(Conductor(c)),u->GaloisCyc(c,u)));
 X:=Sum(gal)*e[3];
 if X[1]<>84 then Error("degree");fi;
 br:=t mod 3;
 if br=fail then return [e,[]];fi;
 B:=Irr(br);chi:=RestrictedClassFunction(X,br);
 s:=SolutionMat(List(B,ValuesOfClassFunction),ValuesOfClassFunction(chi));
 if s=fail then Error("solution");fi;
 K:=ClassPositionsOfKernel(chi);
 ords:=OrdersClassRepresentatives(br);
 ng:=Filtered([1..Length(B)],i->s[i]>0);
 gs:=[];
 for j in [1..Length(ords)] do
   q:=ords[j];
   if j in K or not IsPrime(q) then continue;fi;
   w:=List(ng,k->Sum([0..q-1],a->B[k][PowerMap(br,a,j)])/q);
   AddSet(gs,[q,w]);
 od;
 tau:=Indicator(br,2);
 U:=[];
 for i in ng do
   x:=B[i];
   Frob:=Position(ng,Position(B,GaloisCyc(x,3)));
   dual:=Position(ng,Position(B,ComplexConjugate(x)));
   if dual=fail or Frob=fail then Error("dual or Frob");fi;
   h:=tau[i];
   if not IsInt(h) then h:=2;fi;
   Add(U,[i,x[1],s[i],Frob,dual,h]);
 od;
 return [e,U,gs];
end;;
for e in ENT do
  Print("@@",BrauerTest(e),"\n");
od;
Print("DONE\n");
QUIT;
