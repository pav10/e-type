LoadPackage("primgrp");;
g:=PrimitiveGroup(28,5);;
t:=CharacterTable(g);;
chi:=First(Irr(t),x->x[1]=42);;
cl:=ConjugacyClasses(t);;
ks:=ConjugacyClassesSubgroups(g);;
h:=First(List(ks,Representative),h->Index(g,h)=112 and ScalarProduct(chi,InducedClassFunction(TrivialCharacter(h),g))=1);;
cs:=RightCosets(g,h);;
rep:=ActionHomomorphism(g,cs,OnRight);;
n:=Length(cs);;
w:=List([1..n],i->0);;
for i in [1..Length(cl)] do
 for x in cl[i] do 
  j:=1^Image(rep,x);
  w[j]:=w[j]+chi[i];
 od;
od;
Print(n," ",w[1]," ",Set(w),"\n");
perm:=List(GeneratorsOfGroup(g),x->ListPerm(Image(rep,x),n));;
PrintTo("inputs/u3perm.json","[",w,",",perm,"]\n");
QUIT;
