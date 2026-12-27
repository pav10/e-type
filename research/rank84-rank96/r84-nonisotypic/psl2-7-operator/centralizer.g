# Generators of the centraliser of y = classes.g[ci+1] in Aut(K), written to centralizer_<ci>.g / .json
# usage: gap -q -b centralizer.g < /dev/null   (ci set below)
Read("../psl2-7/ct.g"); Read("classes.g");
G:=Group(List(gens,TransposedMat));;
orb:=Orbit(G,IdentityMat(12)[1],OnRight);;
f:=ActionHomomorphism(G,orb,OnRight);; H:=Image(f);;
perm:=m->PermList(List(orb,v->Position(orb,v*m)));;   # avoids a membership test in the matrix group
for ci in [0, 1, 2, 3, 4, 5, 6, 7] do
  y:=ys[ci+1];; C:=Centralizer(H,perm(y));;
  cg:=List(SmallGeneratingSet(C),g->PreImagesRepresentative(f,g));;
  Assert(0,ForAll(cg,g->g*y=y*g and g*B*TransposedMat(g)=B));
  Print("class ",ci,": |C(y)| = ",Size(C),", ",Length(cg)," generators\n");
  PrintTo(Concatenation("centralizer_",String(ci),".json"),cg,"\n");
od;
QUIT;
