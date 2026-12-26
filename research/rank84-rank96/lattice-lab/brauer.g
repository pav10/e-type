LoadPackage("ctbllib");;
TestBrauer:=function(name,ind)
 local T,irr,br,cf,p,ch,sh,i,x,brv,mat,coeff,bra,seen;
 T:=CharacterTable(name);
 if T=fail then Print("missing ",name,"\n");return;fi;
 irr:=Irr(T);
 for i in ind do 
   ch:=irr[i];
   sh:=Set(List(PrimeResidues(Conductor(ch)),u->GaloisCyc(ch,u)));
   x:=Sum(sh);Print(name," ",i," ",x[1]," | ");
   for p in [2,3,5,7,13,17] do
     if Size(T) mod p <> 0 then continue;fi;
     br:=T mod p;
     if br=fail then Print("??",p," ");continue;fi;
     bra:=Irr(br); 
     mat:=List(bra,ValuesOfClassFunction);
     brv:=RestrictedClassFunction(x,br);
     coeff:=SolutionMat(mat,ValuesOfClassFunction(brv));
     Print("p",p," ",List(Filtered([1..Length(bra)],u->coeff[u]>0),k->[k,bra[k][1],coeff[k]])," ");
   od;
   Print("\n");
 od;
end;;
TestBrauer("U3(3).2",[12]);
TestBrauer("U3(5)",[7]);
TestBrauer("S6(2)",[11]);
TestBrauer("J2.2",[4]);
TestBrauer("A10",[5,7]);
TestBrauer("A9",[9,12]);
TestBrauer("3.G2(3)M2",[28]);
TestBrauer("2.L2(17)",[5,15]);
TestBrauer("L2(43)",[23]);
QUIT;
