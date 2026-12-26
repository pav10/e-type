Read("../psl2-7/ct.g");
G:=Group(List(gens,TransposedMat));;
orb:=Orbit(G,IdentityMat(12)[1],OnRight);;
f:=ActionHomomorphism(G,orb,OnRight);; H:=Image(f);;
Print("H ",Size(H),"\n");
cls:=ConjugacyClasses(H);; Print("classes ",Length(cls),"\n");
mat:=function(p) local h; h:=PreImagesRepresentative(f,p); return h; end;;
# lift check: f is injective? kernel of action on 756 vectors is trivial (contains -1? -v is in orbit, so -1 acts nontrivially)
Print("faithful ",Size(G)=Size(H),"\n");
fixrank:=function(m) return Length(NullspaceIntMat(m-IdentityMat(12))); end;;
ys:=[One(H)];; Append(ys,List(Filtered(cls,c->Order(Representative(c))=3),Representative));;
res:=[];;
for yp in ys do
  y:=mat(yp);; Nl:=NullspaceIntMat(y-IdentityMat(12));; k:=(12-Length(Nl))/2;;
  Nz:=Normalizer(H,Subgroup(H,[yp]));;
  for c in ConjugacyClasses(Nz) do
    cp:=Representative(c);;
    if Order(cp)<=2 and cp*yp*cp^-1=yp^-1 then
      cm:=mat(cp);;
      if Nl=[] then t:=0; else
        # c acts on the row space Nl: solve Nl*cm = A*Nl
        A:=List(Nl*cm,v->SolutionIntMat(Nl,v));;
        t:=Length(NullspaceIntMat(A-IdentityMat(Length(Nl))));;
      fi;
      Add(res,[k,t,Trace(y),Trace(cm),Size(c),y,cm]);
      
    fi;
  od;
od;
PrintTo("aut_pairs_raw.json","[",JoinStringsWithSeparator(List(res,r->Concatenation("{\"k\":",String(r[1]),",\"t\":",String(r[2]),",\"y\":",String(r[6]),",\"c\":",String(r[7]),"}")),","),"]\n"); 
QUIT;
