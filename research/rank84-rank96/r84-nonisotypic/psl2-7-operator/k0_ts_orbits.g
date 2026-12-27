# Orbits of Aut(K) on totally singular subspaces of K/2K (dims 1..6); writes ts_reps_<r>.json (bases mod 2).
Read("../psl2-7/ct.g");
F:=GF(2);; mats:=List(gens,g->TransposedMat(g)*One(F));;
H:=Group(mats);;
q:=v->Int((List(v,IntFFE)*B*List(v,IntFFE))/2) mod 2;;
bil:=function(u,v) return (List(u,IntFFE)*B*List(v,IntFFE)) mod 2; end;;
V:=F^12;; pts:=Filtered(Elements(V),v->not IsZero(v));;
hom:=ActionHomomorphism(H,pts,OnRight);; Hp:=Image(hom);;
sing:=Filtered([1..Length(pts)],i->q(pts[i])=0);;
setof:=Wb->Set(List(Filtered(Elements(Subspace(V,Wb)),v->not IsZero(v)),v->Position(pts,v)));;
total:=[];; reps:=[[]];;
for r in [1..6] do
  new:=[];; newsets:=[];; newstab:=[];; tot:=0;;
  for W in reps do
    if W=[] then S:=Hp; Wset:=[]; else Wset:=setof(W); S:=Stabilizer(Hp,Wset,OnSets); fi;
    cand:=Filtered(sing,i->not i in Wset and ForAll(W,w->bil(pts[i],w)=0));;
    for o in Orbits(S,cand) do
      U:=Concatenation(W,[pts[o[1]]]);; Us:=setof(U);;
      St:=Stabilizer(Hp,Us,OnSets);; 
      dup:=false;;
      for j in [1..Length(new)] do
        if Size(newstab[j])=Size(St) and RepresentativeAction(Hp,newsets[j],Us,OnSets)<>fail then dup:=true; break; fi;
      od;
      if not dup then Add(new,U); Add(newsets,Us); Add(newstab,St); tot:=tot+Size(Hp)/Size(St); fi;
    od;
  od;
  PrintTo(Concatenation("ts_reps_",String(r),".json"), List(new, U->List(U, v->List(v, IntFFE))), "\n");
  reps:=new;; Print("dim ",r,": ",Length(reps)," orbits, total ",tot,", stabiliser orders ",List(newstab,Size),"\n");
od;
QUIT;
