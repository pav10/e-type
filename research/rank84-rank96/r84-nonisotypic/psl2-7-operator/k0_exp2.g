# k = 0, glue exponent 2: involutions of Aut(K) (classes), written to data_k0/exp2_involutions.json
Read("../psl2-7/ct.g");
G:=Group(List(gens,TransposedMat));; Print(Size(G),"\n");
cl:=Filtered(ConjugacyClasses(G),c->Order(Representative(c))=2);;
reps:=List(cl,c->TransposedMat(Representative(c)));;
Print(List(reps,TraceMat),"\n");
PrintTo("data_k0/exp2_involutions.json",reps,"\n");
QUIT;
