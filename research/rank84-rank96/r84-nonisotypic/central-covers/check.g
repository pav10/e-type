LoadPackage("ctbllib");;
t:=CharacterTable("2.L3(2)");;
b:=t mod 2;;
h:=CharacterTable("Isoclinic(2.L3(2).2)");;
if PossibleClassFusions(t,h)<>[[1,2,3,4,5,6,7,8,9,8,9],[1,2,3,4,5,7,6,8,9,8,9]] then Error("fusion"); fi;
if List(Irr(b),v->v[1])<>[1,3,3,8] then Error("simple degrees");fi;
for i in [4,9,10] do
    if SolutionMat(List(Irr(b),ValuesOfClassFunction),
      ValuesOfClassFunction(RestrictedClassFunction(Irr(t)[i],b)))<>[0,1,1,0] then Error("decomposition");fi;
od;
if PowerMap(t,2,6)<>3 or PowerMap(t,2,3)<>2 then Error("powers"); fi;
brau:=b;;
for prime in [3,7] do
    brau:=t mod prime;;
    vals:=List([2,3,4],i->SolutionMat(List(Irr(brau),ValuesOfClassFunction),
             ValuesOfClassFunction(RestrictedClassFunction(Irr(t)[i],brau))));;
    dims:=List(vals,v->Concatenation(List([1..Length(v)],i->List([1..v[i]],j->Irr(brau)[i][1]))));;
    if prime=3 and (dims<>[[3],[3],[6]] or vals[1]=vals[2]) then Error("mod 3");fi;
    if prime=7 and dims<>[[3],[3],[1,5]] then Error("mod 7");fi;
od;
Print("Verified mod-three and mod-seven composition degrees\n");
Print("Verified class fusions, modular degrees, mod-2 reductions and powers\n");
QUIT;
