# Check that classes.json (= classes.g) lists the identity and one representative of each
# conjugacy class of elements of order 3 in Aut(K), K = Coxeter-Todd (generators from ../psl2-7/ct.g).
# Run from this directory:  gap -q -b verify_classes.g < /dev/null
Read("../psl2-7/ct.g"); Read("classes.g");
G:=Group(List(gens,TransposedMat));;
orb:=Orbit(G,IdentityMat(12)[1],OnRight);;
f:=ActionHomomorphism(G,orb,OnRight);; H:=Image(f);;
perm:=m->PermList(List(orb,v->Position(orb,v*m)));;   # avoids a membership test in the matrix group
Print("|Aut K| = ",Size(H),"\n");
Assert(0,ForAll(ys,y->y*B*TransposedMat(y)=B and perm(y) in H));
cls:=Filtered(ConjugacyClasses(H),c->Order(Representative(c))=3);;
hit:=List(cls,c->Number(ys,y->Order(y)=3 and IsConjugate(H,perm(y),Representative(c))));
Print("order-3 classes: ",Length(cls),"  representatives found per class: ",hit,
      "  identity present: ",IdentityMat(12) in ys,"\n");
for c in cls do
  y:=First(ys,y->Order(y)=3 and IsConjugate(H,perm(y),Representative(c)));
  Print("  class size ",Size(c),"  trace ",Trace(y),"  fixed rank ",Length(NullspaceIntMat(y-IdentityMat(12))),
        "  index in classes.json ",Position(ys,y)-1,"\n");
od;
QUIT;
