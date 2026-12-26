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
for name in ["L2(7)", "L2(7).2", "2.L2(7)", "2.L2(7).2",
             "Isoclinic(2.L3(2).2)", "L2(8)", "L2(8).3", "U3(3)", "U3(3).2"] do
    ExportRanks84(name);
od;
QUIT;
