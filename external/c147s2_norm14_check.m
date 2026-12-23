// Load rank84-conductor147-switch-02.m first (defines G).  Norm of row u is (u*G*Transpose(u))[1,1].
u := Matrix(Integers(), 1, 84, [
  -4, 5, 17, 17, -9, -4, -4, 8, 0, 2, -9, 15, 6, 2, 4, 0, 12, -19, 1, -5, -15, 8, 9, 15, 2, -5, 0, -5, -7, -7, -1, -5, 4, -5, -1, -6, -6, 2, -1, -2, -2, -2, -2, 0, 2, -2, 0, 3, 1, -2, -3, -1, -2, -2, -2, -2, -1, 1, 0, 2, 1, 0, -1, 0, 0, 0, 0, 1, -1, -1, 0, 1, 1, 1, 0, 0, 1, -1, -2, -1, 1, 0, 0, -1
]);
assert u ne 0;
assert (u*G*Transpose(u))[1,1] eq 14;
print "norm-14 vector verified: candidate rejected";
