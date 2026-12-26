Test17:=function(name,gens,p)
 local M,fac,gen,soc,rad,subs;
 gen:=List(gens,g->TransposedMat(g)*One(GF(p)));
 M:=GModuleByMats(gen,GF(p));
 fac:=MTX.CollectedFactors(M);
 Print(name," p=",p," factors ",List(fac,t->[MTX.Dimension(t[1]),MTX.DegreeSplittingField(t[1]),t[2]]));
 soc:=MTX.BasisSocle(M);rad:=MTX.BasisRadical(M);
 Print(" socle dimension ",Length(soc)," head dimension ",Length(gen[1])-Length(rad),"\n");
end;;
for a in DATA do Test17(a[1],a[2],a[3]);od;
QUIT;
