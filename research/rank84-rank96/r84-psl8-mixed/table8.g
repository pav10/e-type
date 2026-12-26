# GAP with the Character Table Library. Verify the ordinary and modular data.
LoadPackage("ctbllib");;
display8 := function(name)
    local G,irr,seen,i,chi,gal,rows,X,b,bi,info,regular,reg7,reg2,r,g,m;
    G:=CharacterTable(name);
    irr:=Irr(G);
    b:=G mod 3;
    bi:=Irr(b);
    regular:=OrdersClassRepresentatives(b);
    reg7:=Positions(regular,7);
    reg2:=Positions(regular,2);
    if name="L2(8)" and Collected(List([1..6],j->PowerMap(G,j,4)))<>[[4,2],[5,2],[6,2]] then Error("order-seven powers"); fi;
    info:=[];
    for g in bi do
        Add(info,[g[1],Position(bi,GaloisCyc(g,3)),ValuesOfClassFunction(g){reg2},Sum(ValuesOfClassFunction(g){reg7})]);
    od;
    seen:=[];rows:=[];
    for i in [1..Length(irr)] do
        if i in seen then continue;fi;
        chi:=irr[i];
        gal:=Set(List(PrimeResidues(Conductor(chi)),z->GaloisCyc(chi,z)));
        Append(seen,List(gal,g->Position(irr,g)));
        X:=Sum(gal);
        m:=SolutionMat(List(bi,ValuesOfClassFunction),ValuesOfClassFunction(RestrictedClassFunction(X,b)));
        Add(rows,[i,ValuesOfClassFunction(X),m]);
    od;
    Print("@@",[name,OrdersClassRepresentatives(G),info,rows],"\n");
end;;
display8("L2(8)");
display8("L2(8).3");
sub:=CharacterTable("L2(8)");; ext:=CharacterTable("L2(8).3");;
fusions:=PossibleClassFusions(sub,ext);;
Print("@@",Set(fusions),"\n");
QUIT;
