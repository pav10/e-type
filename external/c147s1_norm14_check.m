// Load rank84-conductor147-switch-01.m first (defines G).  Norm of row u is (u*G*Transpose(u))[1,1].
u := Matrix(Integers(), 1, 84, [
  3, -4, -17, -6, -20, 4, -16, 27, 12, -13, 7, -1, 15, 3, -6, -9, 4, 10, -8, -6, -6, 6, 6, 10, -3, 5, 6, 2, -6, -5, 1, 3, -10, 3, 7, 6, -2, 5, 1, -9, 5, -5, 2, -3, -1, -4, 1, -4, 2, -2, 5, -2, -3, -2, 2, 0, 0, 1, -1, 1, 0, -1, 0, -2, 1, 1, 0, 1, 0, 1, -2, -1, -1, -1, -1, -1, 1, 1, 0, 0, 0, -1, 1, 1
]);
assert u ne 0;
assert (u*G*Transpose(u))[1,1] eq 14;
print "norm-14 vector verified: candidate rejected";
