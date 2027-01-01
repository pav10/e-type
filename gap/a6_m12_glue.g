# 2x2.M12 (4660): glue exponents inside X = 20a+12a and Y = 20b+12b, between X and Y, and field of the 10s.
LoadPackage("ctbllib"); Read("/home/user/e-type/gap/a3_cexp.g");
t := CharacterTable("2x2.M12"); irr := Irr(t);
for cons in [[31, 35], [32, 36]] do Dd := GlueSetup(t, cons); Print(cons, " c = ", GlueExpS(Dd, [true, false]), "\n"); od;
Dd := GlueSetup(t, [31, 32, 35, 36]); Print("X vs Y: ", GlueExpS(Dd, [true, false, true, false]), "\n");
Print("field of chi31: ", Field(Rationals, irr[31]), "  chi32: ", Field(Rationals, irr[32]), "\n");
QUIT;
