G:=GL(6,2);;
H:=Group(List(data,x->x*One(GF(2))));;
Print("stab ",Size(H)," |GL| ",Size(G),"\n");
for k in [0..3] do
  u:=IdentityMat(6,GF(2));;
  for i in [1..k] do u{[2*i-1,2*i]}{[2*i-1,2*i]}:=[[0,1],[1,1]]*One(GF(2));od;
  C:=Centralizer(G,u);;
  Print("k ",k," C ",Size(C),"\n");
  A:=List(DoubleCosets(G,C,H),x->u^Representative(x));;
  Print("length ",Length(A),"\n");
  for g in A do
    Print("@@",List(g,row->Sum([1..6],i->2^(i-1)*IntFFE(row[i]))),"\n");
  od;
od;
Print("DONE\n");
QUIT;
