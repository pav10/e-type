# Recreate the character audit with GAP and the ordinary and Brauer library tables.
LoadPackage("ctbllib");;
Audit84:=function(e)
 local T,c,X,ker,sz,k,os,qord,idx,ord,fix,br,B,h,m,U,j,l,u,v,J,ng,fr,du,ind,falls,avoid,
       L,G,P,S,Q,n,I,R,C,control,n3,n7,N,d,V,e0,K0,A,B0,H,X0,ds,sizes,rat;
 T:=CharacterTable(e[1]); c:=Irr(T)[e[2]];
 X:=Sum(Set(List(PrimeResidues(Conductor(c)),z->GaloisCyc(c,z))))*e[3];
 ker:=ClassPositionsOfKernel(X);sz:=SizesConjugacyClasses(T);k:=Sum(sz{ker});
 if Size(T)<>e[4]*k or X[1]<>84 then Error("check dimension or group order");fi;
 if e[4] mod 5=0 then return ["five"];fi;
 if e[4] mod 343=0 then return ["seven"];fi;
 os:=OrdersClassRepresentatives(T);
 qord:=List([1..Length(os)],i->First(DivisorsInt(os[i]),d->PowerMap(T,d,i) in ker));
 fix:=function(q)
   return Set(Positions(qord,q),i->(84+(q-1)*X[i])/q);
 end;
 for j in Set(FactorsInt(e[4])) do
   if not j in [2,3,7,11,43] or (j=7 and not IsSubset([0,12],fix(7))) or
      (j=11 and fix(11)<>[4]) or (j=43 and fix(43)<>[0]) then return ["prime",j,fix(j)];fi;
 od;
 if ForAny(fix(2),i->i>0 and (i<36 or i>48)) then return ["two",fix(2)];fi;
 if ForAny(fix(3),i->i>48 or (i>0 and i<22)) then return ["three",fix(3)];fi;
 br:=T mod 3;
 if br<>fail then
   B:=Irr(br);h:=RestrictedClassFunction(X,br);
   m:=SolutionMat(List(B,ValuesOfClassFunction),ValuesOfClassFunction(h));
   if m=fail or ForAny(m,x->not IsInt(x) or x<0) then Error("decomposition");fi;
   J:=Filtered([1..Length(B)],i->m[i]>0);
   U:=[];ind:=Indicator(br,2);
   for j in J do
     v:=B[j];fr:=Position(J,Position(B,GaloisCyc(v,3)));
     du:=Position(J,Position(B,ComplexConjugate(v)));
     if du=fail or fr=fail then Error("orbits");fi;
     Add(U,[v[1],m[j],fr,du,Position([false,true],ind[j]=-1)-1]);
   od;
   avoid:=function(y)
     local i;
     for i in [1..Length(y)] do
       if y[i]<>y[U[i][3]] or y[i]<>y[U[i][4]] then return false;fi;
       if U[i][5]=1 and y[i] mod 2=1 then return false;fi;
     od;
     return Sum([1..Length(y)],i->y[i]*U[i][1])=42;
   end;
   if not ForAny(Cartesian(List(U,u->[0..u[2]])),avoid) then return ["brauer",U];fi;
 fi;
 L:=Filtered(ClassPositionsOfNormalSubgroups(T),S->IsSubset(S,ker));
 n3:=Sum(sz{Positions(qord,3)})/k;
 n7:=Sum(sz{Positions(qord,7)})/k;
 for S in L do
    n:=Sum(sz{S})/k;
    if not n in [8,64] then continue;fi;
    I:=Difference(S,ker);
    if ForAny(I,i->qord[i]<>2) then continue;fi;
    R:=Filtered(I,i->X[i]=-12);
    if n=8 and I=R then
       C:=Sum(sz{Filtered(Positions(qord,6),j->PowerMap(T,3,j) in I)})/k;
       if C<7*n3 then return ["fano",n3,C];fi;
    fi;
    if n=64 and Sum(sz{R})=21*k and ForAll(Difference(I,R),i->X[i]=4) then
       C:=Sum(sz{Filtered(Positions(qord,14),j->PowerMap(T,7,j) in I)})/k;
       if C=0 and n7>0 and 6*e[4]/n7 mod 9=0 and e[4] mod 27<>0
          and ForAll(fix(3),i->i>=26)
          then return ["six",n7,fix(3)];fi;
    fi;
 od;
 # Last six cases. The normal subgroup of order 12096 has a unique
 # nontrivial proper subgroup normal in the image, of order 6048.
 sizes:=List(L,S->Sum(sz{S})/k);
 if e[4] in [36288,72576] then
    if Size(Positions(sizes,12096))<>1 or Size(Positions(sizes,6048))<>1 then Error("normal sizes");fi;
    H:=L[Position(sizes,12096)];K0:=L[Position(sizes,e[4]/12096)];
    N:=L[Position(sizes,6048)];
    if not (IsSubset(H,N) and Intersection(H,K0)=ker and not 2 in sizes) then Error("normal pair");fi;
    if ForAny(L,I->IsSubset(N,I) and I<>ker and I<>N) then Error("minimal normal");fi;
    if 84*e[3]<>84 or X[1]<>84 then Error("multiplicity");fi;
    return ["unitary",Set(sizes)];
 fi;
 return ["unresolved"];
end;;
for e in ENT do
  Print("@@",[e,Audit84(e)],"\n");
od;
Print("DONE\n");QUIT;
