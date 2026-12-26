LoadPackage("ctbllib");;
b:=CharacterTable("U3(3).2");; v:=b mod 3;; fm:=GetFusionMap(v,b);;
local_dummy:=0;; n:=0;; c:=0;;
part:=function(ev,n) local res,d; res:=[];
  for d in DivisorsInt(n) do Add(res,[d,Sum(Filtered([1..n],k->n/Gcd(n,k)=d),k->ev[k])]); od; return res; end;
for c in [2,5,6,9,11,12,14] do
  n:=OrdersClassRepresentatives(b)[c];
  Print("CLASS ",c," ",n," ",PowerMap(b,2)[c],"\n");
  Print("ORD ",List(Irr(b),x->part(EigenvaluesChar(b,x,c),n)),"\n");
  Print("BR ",List(Irr(v),x->part(EigenvaluesChar(v,x,Position(fm,c)),n)),"\n");
od;
QUIT;
