# 2-adic spreads of D8-invariant lattices in N (x) Q_2^2 (N = Z^2 with the D8 2-dim rep; classes Z^2 and D = {x = y mod 2}).
LoadPackage("ctbllib"); Read("/home/user/e-type/gap/a6_iso_bfs.g");
r := [[0,-1],[1,0]]; s := [[1,0],[0,-1]];
cnt := IsoBFS([r, s], IdentityMat(2), [IdentityMat(2), [[1,1],[1,-1]]], 2, 40, "/home/user/e-type/results/a6_3a6_d8_spreads.txt");
Print("counts ", cnt, "\n");
t := CharacterTable("3^4.A6.D8"); irr := Irr(t); ker := ClassPositionsOfKernel(irr[5]);
for k in [33, 34] do
  Print(k, ": order-3 classes in ker(chi5) with value -30: ", Filtered(ker, i -> OrdersClassRepresentatives(t)[i] = 3 and irr[k][i] = -30),
    "  all order-3 values in ker: ", List(Filtered(ker, i -> OrdersClassRepresentatives(t)[i] = 3), i -> irr[k][i]), "\n");
od;
Print("counts ", cnt, "\n"); QUIT;
