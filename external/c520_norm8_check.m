// Load rank96-conductor520-gram.m first (defines G).  Convention as there: norm of row u is u*G*Transpose(u).
u := Matrix(Integers(), 1, 96, [
  6, -29, -23, 2, -21, -25, 3, -10, -28, 15, 1, -23, 22, 20, -12, 27, 37, 0, 28, 45, 12, 14, 47, 9, 9, 27, -4, -4, 20, -16, -32, 12, -19, -39, -6, -13, -43, -21, -2, -41, -18, -4, -36, -6, 1, -12, -8, 19, 0, 5, 38, 9, 13, 32, 24, 8, 34, 17, -7, 27, 13, -2, 1, 13, -14, -11, 17, -27, -15, -11, -23, -19, -20, -14, -38, -6, -16, -10, 1, -3, -1, 8, 29, -1, 19, 17, 10, 13, 10, 16, -7, 6, 5, -1, 2, -4
]);
assert u ne 0;
assert (u*G*Transpose(u))[1,1] eq 8;
print "norm-8 vector verified: the lattice is not extremal";
