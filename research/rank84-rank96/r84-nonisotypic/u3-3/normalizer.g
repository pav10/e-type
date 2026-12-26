# Run through verify_u3_mixed.py --regenerate using GAP with CTblLib and PrimGrp.
# Inputs gram and mat are the Gram and automorphism matrices of K, in columns.
LoadPackage("ctbllib");;
LoadPackage("primgrp");;
Gtab:=CharacterTable("U3(3)");; Htab:=CharacterTable("U3(3).2");;
Assert(0,GetFusionMap(Gtab,Htab)=[1,2,3,4,5,5,6,7,8,8,9,9,10,10]);
Assert(0,PowerMap(Gtab,2)[11]=5 and PowerMap(Htab,2)[9]=5);
H:=PrimitiveGroup(28,5);; G:=DerivedSubgroup(H);;
Assert(0,Size(H)=12096 and Size(G)=6048 and IsSimpleGroup(G) and Transitivity(G)=2);
P:=SylowSubgroup(G,7);; N:=Normalizer(H,P);; v:=First(N,t->Order(t)=6);;
Assert(0,Size(N)=42 and Size(Centralizer(H,v^2))=18 and not v^3 in G);
Assert(0,NrMovedPoints(v^3)=24 and Size(Centralizer(H,P))=7);
Assert(0,ForAll(mat,t->TransposedMat(t)*gram*t=gram));
A:=Group(List(mat,TransposedMat));;
roots:=Orbit(A,IdentityMat(12)[1]);;
f:=ActionHomomorphism(A,roots,OnRight);; B:=Image(f);;
Assert(0,Length(roots)=756 and RankMat(roots)=12 and Size(B)=78382080);
w:=3*gram^-1;; duals:=Orbit(A,w[1]);;
Assert(0,Length(duals)=756 and duals[1]*gram*duals[1]=12);
marked:=Filtered(duals,y->(y*gram*duals[1]=6) and not ForAll(y+duals[1],a->a mod 3=0) and not ForAll(y-duals[1],a->a mod 3=0));;
Assert(0,Length(marked)=80 and RankMat(marked)=11);
R:=NullspaceMat(gram*One(GF(3)));;
Assert(0,Length(R)=6);
cc:=ConjugacyClasses(B);; Assert(0,Length(cc)=155 and Sum(cc,Size)=Size(B));
T:=[];;
for c in cc do
 u:=Representative(c);
 if 6 mod Order(u)=0 then
  x:=PreImagesRepresentative(f,u);
  Assert(0,x^6=IdentityMat(12));
  a:=RankMat(R*(x^3+IdentityMat(12)));
  Add(T,[TraceMat(x^3),TraceMat(x^2),TraceMat(x),a]);
 fi;
od;
Print("@@",Set(T),"\n");
QUIT;
