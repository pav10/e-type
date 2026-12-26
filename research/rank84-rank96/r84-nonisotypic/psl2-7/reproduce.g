LoadPackage("ctbllib");;
ExportRanks84 := function(name)
    local t, chars, indicators, orders, sizes, covered, rows, b, simples, basis,
          brauer, values, i, c, orbit, ids, m, tag;
    t := CharacterTable(name);
    if t = fail then
        Print("MISSING ", name, "\n");
        return;
    fi;
    chars := Irr(t);
    indicators := Indicator(t, 2);
    orders := OrdersClassRepresentatives(t);
    sizes := SizesConjugacyClasses(t);
    b := t mod 3;
    brauer := [];
    if b <> fail then
        simples := Irr(b);
        basis := List(simples, ValuesOfClassFunction);
        brauer := [
            List(PositionsProperty(orders, o -> o mod 3 <> 0), a -> orders[a]),
            List(simples, v -> Position(simples, GaloisCyc(v, 3))),
            List(simples, v -> Position(simples, ComplexConjugate(v))),
            Indicator(b, 2), basis
        ];
        if ForAny(Flat(brauer{[1,2,3,4]}), i -> not IsInt(i)) then
            Error("Incomplete Brauer metadata");
        fi;
    fi;
    covered := [];
    rows := [];
    for i in [1..Length(chars)] do
        if i in covered then continue; fi;
        c := chars[i];
        orbit := Set(List(PrimeResidues(Conductor(c)), a -> GaloisCyc(c, a)));
        ids := Set(List(orbit, a -> Position(chars, a)));
        Append(covered, ids);
        tag := 1;
        if indicators[i] = -1 then tag := 2; fi;
        c := tag * Sum(orbit);
        values := ValuesOfClassFunction(c);
        if ForAny(values, a -> not IsInt(a)) then Error("Expected integral trace"); fi;
        if b = fail then
            m := [];
        else
            m := SolutionMat(basis, ValuesOfClassFunction(RestrictedClassFunction(c, b)));
            if m = fail or ForAny(m,a -> not IsInt(a) or a < 0) then
                Error("Invalid Brauer decomposition");
            fi;
        fi;
        Add(rows, [ids, tag, values, m]);
    od;
    if b <> fail then
        # An individual simple Brauer character need not be rational.
        # Average its values over the actual powers of a prime-order element.
        brauer[5] := List(brauer[5], a -> List([1..Length(a)], function(i)
            local q, f;
            if i = 1 then return a[1]; fi;
            q := brauer[1][i];
            if IsPrimeInt(q) then
                f := Sum([1..q], j -> a[PowerMap(b,j,i)]) / q;
                if not IsInt(f) then Error("Expected fixed rank"); fi;
                return f;
            fi;
            return 0;
        end));
    fi;
    Print("@@", [name, Identifier(t), Size(t), orders, sizes, rows, brauer], "\n");
end;;
for name in ["L2(7)","L2(7).2"] do
    ExportRanks84(name);
    Print("##",DecompositionMatrix(CharacterTable(name) mod 7),"\n");
od;
Read("ct.g");
if not ForAll(gens,g->TransposedMat(g)*B*g=B) then Error("isometry");fi;
if Determinant(B)<>729 or B<>TransposedMat(B) or
   not ForAll([1..12],n->Determinant(B{[1..n]}{[1..n]})>0 and B[n][n]=4) then
    Error("Gram matrix");
fi;
dual:=3*B^-1;;
if not ForAll(Flat(dual),IsInt) or not ForAll([1..12],n->dual[n][n] mod 2=0) then
    Error("scaled dual");
fi;
for form in [B,dual] do
    sv:=ShortestVectors(form,4);;
    if Length(sv.vectors)<>378 or Set(sv.norms)<>[4] then Error("shell");fi;
od;
G:=Group(List(gens,TransposedMat));;
orb:=Orbit(G,IdentityMat(12)[1],OnRight);;
if Length(orb)<>756 then Error("orbit");fi;
f:=ActionHomomorphism(G,orb,OnRight);;
H:=Image(f);;
if Size(H)<>78382080 then Error("group");fi;
pairing:=orb*B*TransposedMat(orb);;
sig:=function(t) return Collected(TransposedMat(pairing{t}));end;;
M:=H;; J:=[];; k:=0;; sigK:=[];; sizes:=[];
for i in [1,2,3,5,4,6,7,8,9,10,11,12] do
    k:=Position(orb,IdentityMat(12)[i]);
    s:=Filtered([1..756],z->ForAll(J,j->pairing[z][j]=pairing[k][j]));
    if Length(s)>Length(Orbit(M,k)) then
        sigK:=sig(Concatenation(J,[k]));
        s:=Filtered(s,z->sig(Concatenation(J,[z]))=sigK);
    fi;
    if Set(s)<>Set(Orbit(M,k)) then Error("orbit upper bound");fi;
    Add(sizes,Length(s));
    M:=Stabilizer(M,k); Add(J,k);
od;
Print("CT full automorphism group ",Size(H)," stabilizer indices ",sizes,"\n");
tup:=function(g)
    local h;
    h:=PreImagesRepresentative(f,g);
    return [Trace(h^2),Trace(h^3),Trace(h)];
end;;
Print("%%",Set(Filtered(List(ConjugacyClasses(H),Representative),g->6 mod Order(g)=0),tup),"\n");
QUIT;
