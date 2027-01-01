# 2x2.M12: 2-modular composition factors of the constituents (the 20s have only 10-dimensional factors).
LoadPackage("ctbllib");
t := CharacterTable("2x2.M12"); bt := t mod 2; dec := DecompositionMatrix(bt);
Print("2-Brauer degrees ", List(Irr(bt), x -> x[1]), "\n");
for k in [31, 32, 33, 34, 35, 36] do Print(k, " mod 2 = ", List(PositionsProperty(dec[k], x -> x <> 0), i -> [dec[k][i], Irr(bt)[i][1]]), "\n"); od;
QUIT;
