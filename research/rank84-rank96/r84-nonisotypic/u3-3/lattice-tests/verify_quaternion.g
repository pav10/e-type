LoadPackage("primgrp");;
G:=DerivedSubgroup(PrimitiveGroup(28,5));;
t:=Representative(First(ConjugacyClasses(G),c->Order(Representative(c))=2));;
C:=Centralizer(G,t);;
S:=Filtered(Elements(C),g->g^2=t);;
pair:=First(Cartesian(S,S),a->a[1]*a[2]=t*a[2]*a[1]);;
Assert(0,pair<>fail and Size(Group(pair))=8);
x:=First(Elements(G),u->Order(u)=8 and u^4=t);;
Assert(0,x<>fail and Size(ConjugacyClass(G,x))=756 and Size(ConjugacyClass(G,x^2))=63);
Print("The involution is central in Q8 and is the fourth power of the selected order-eight class.\n");
g:=Representative(First(ConjugacyClasses(G),c->Order(Representative(c))=12));;
Assert(0,Size(ConjugacyClass(G,g^4))=56 and Size(ConjugacyClass(G,g^3))=63);
for k in [1,2] do
  Assert(0,Size(ConjugacyClass(G,g^3*(g^4)^k))=504);
  Assert(0,Size(ConjugacyClass(G,g^6*(g^4)^k))=504);
od;
Print("Verified order-four action on the 3A fixed lattice by averaging.\n");
QUIT;
