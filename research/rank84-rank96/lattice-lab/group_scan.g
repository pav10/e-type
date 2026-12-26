# Generalized character screen for both targets. Keep isotypic sums as well.
LoadPackage("ctbllib");;
Scan := function(nm,t,N,allowed)
  local irr,seen,i,chi,d,gal,ind,ords,ker,tk,fo,c,chars,fac,s,kk,g,real,ok,lo,h,pow,V,fd,x,rd,hit,a,cs,order,kerord,qd,q,good,cf,st,cd,n,k,j,m,sgn;
  irr:=Irr(t); ords:= OrdersClassRepresentatives(t);seen:=[];
  ind:=fail;
  for i in [1..Length(irr)] do
    if i in seen then continue;fi;
    chi:=irr[i];d:=chi[1];
    if not N mod d=0 then continue;fi;
    cf:=Conductor(chi);
    gal:=Set(List(PrimeResidues(cf),k->GaloisCyc(chi,k)));
    Append(seen,List(gal,g->Position(irr,g)));
    if N mod (d*Length(gal))<>0 then continue;fi;
    fac:=N/(d*Length(gal));
    if ind=fail then ind:=Indicator(t,2);fi;
    if ind[i]=-1 and fac mod 2<>0 then continue;fi;
    x:=fac*Sum(gal);
    ker:=ClassPositionsOfKernel(x);
    kerord:=Sum(SizesConjugacyClasses(t){ker});
    if Size(t)/kerord < 2 then continue;fi;
    good:=true;
    for c in [1..Length(ords)] do
      if IsPrime(ords[c]) and not c in ker then
        q:=ords[c];
        fd:=(N+(q-1)*x[c])/q;
        if not [q,fd] in allowed then good:=false;break;fi;
      fi;
    od;
    if not good then continue;fi;
    cs:=[];g:=0;
    for c in [1..Length(ords)] do
      if c in ker then continue;fi;
      order:=First(DivisorsInt(ords[c]),j->PowerMap(t,j,c) in ker);
      V:=List(DivisorsInt(order),j->x[PowerMap(t,order/j,c)]);
      AddSet(cs,[order,V]);
      if ords[c]<=500 then
         a:=Sum([1..ords[c]],k->chi[PowerMap(t,k,c)])/ords[c];
         g:=Gcd(g,a);
      fi;
    od;
    Print("@@",[N,nm,Size(t)/kerord,i,d,Length(gal),cf,ind[i],fac,g,cs],"\n");
  od;
end;;
for nm in AllCharacterTableNames() do
  t:=CharacterTable(nm);;
  if t=fail or Size(t)>10^13 then continue;fi;
  Scan(nm,t,84,allow84);
  Scan(nm,t,96,allow96);
od;
Print("DONE\n");
QUIT;
