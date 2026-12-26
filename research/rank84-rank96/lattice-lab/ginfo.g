LoadPackage("ctbllib");;
Info84 := function(nm)
  local t, irr, chi,o,idx,ind,gal,num,recog,m,Y,cc,ord,j,k,r,Z,b,sol;
  t:=CharacterTable(nm); if t=fail then Print("no ",nm,"\n");return; fi;
  irr:=Irr(t); ind:=Indicator(t,2);
  Print(nm," size ",Size(t)," irr ",Length(irr)," classes ",List(OrdersClassRepresentatives(t),String),"\n");
  for idx in [1..Length(irr)] do
    chi:=irr[idx];
    gal:=Set(List(PrimeResidues(Conductor(chi)),k->GaloisCyc(chi,k)));
    num:=chi[1]*Length(gal);
    if (84 mod num <> 0 or num<21) and (96 mod num<>0 or num<24) then continue;fi;
    Print(idx," d=",chi[1]," orb=",List(gal,k->Position(irr,k))," ind=",ind[idx]," cf=",Conductor(chi)," |ker|=",Sum(SizesConjugacyClasses(t){ClassPositionsOfKernel(chi)}),"\n");
  od;
end;;
for nm in ["3.G2(3)M2","U3(3).2","J2.2","U3(5)","A10","S6(2)","2.L2(17)"] do Info84(nm);od;
QUIT;
