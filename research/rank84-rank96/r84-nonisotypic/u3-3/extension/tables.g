LoadPackage("ctbllib");;
a:=CharacterTable("U3(3)");; b:=CharacterTable("U3(3).2");;
f:=PossibleClassFusions(a,b);;
Print("FUSIONS ",f,"\n");
for ff in f do
  Print("CHAR ",List(Irr(b),c->SolutionMat(List(Irr(a),ValuesOfClassFunction),ValuesOfClassFunction(c){ff})),"\n");
od;
u:=a mod 3;; v:=b mod 3;; br:=[];;
for ff in f do
  br:=List(GetFusionMap(u,a),i->Position(GetFusionMap(v,b),ff[i]));;
  Print("BRAUER ",List(Irr(v),c->SolutionMat(List(Irr(u),ValuesOfClassFunction),ValuesOfClassFunction(c){br})),"\n");
od;
QUIT;
