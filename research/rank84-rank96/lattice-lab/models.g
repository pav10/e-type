LoadPackage("primgrp");;
GetPrim:=function(n,m)
 local i,l,g,gr,h,acts,t,I,cl,pm,inv,ii,k,ks,s,xt;
 for i in [1..NrPrimitiveGroups(n)] do 
  if Size(PrimitiveGroup(n,i))=m then
    g:=PrimitiveGroup(n,i);Print(n," ",i," ",StructureDescription(g)," ",Size(g)," ",String(GeneratorsOfGroup(g)),"\n");
    t:=CharacterTable(g);I:=Irr(t);cl:=ConjugacyClasses(g);
    Print("chars ",List(I,x->[x[1],Conductor(x)]),"\n"); 
    if m<20000 then
      ks:=ConjugacyClassesSubgroups(g);
    else
      ks:=MaximalSubgroupClassReps(g);
    fi;
    for k in [1..Length(ks)] do
      if m<20000 then h:=Representative(ks[k]);else h:=ks[k];fi;
      if Index(g,h)>850 then continue;fi;
      s:=TrivialCharacter(h);
      xt:=InducedClassFunction(s,g);
      ii:=List(Filtered(I,x->x[1] in [42,84] and ScalarProduct(x,xt)>0), x->[Position(I,x),x[1],ScalarProduct(x,xt)]);
      if Length(ii)>0 then Print(" index ",Index(g,h)," k ",k," ",StructureDescription(h)," ",ii,"\n");fi;
    od;
  fi;
 od;
end;;
GetPrim(28,12096);
GetPrim(100,1209600);
GetPrim(9,181440);
QUIT;
