#!/usr/bin/env python3
"""MW128: dual vectors of norm exactly 6 in the tau-fixed 64-dimensional sublattice of L* (found by BKZ), and the
depth and height of the corresponding points pi^k w of L.  Usage: mw128_dual_norm6.py mats.json (from mw128_shift_group.py)"""
import sys, json
import os; R=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
import cypari2
from fpylll import IntegerMatrix, LLL, BKZ, GSO
from fpylll.algorithms.bkz2 import BKZReduction
pari = cypari2.Pari(); pari.allocatemem(4*10**9)
mats=json.load(open(sys.argv[1]))
pari("G = %s; Gi = G^-1" % json.load(open(R+"/results/mw128_gram.json"))["G"])
pari("PHI = %s" % json.load(open(R+"/results/mw128_gens.json"))["phi"])
pari("M = G * (%s) * Gi" % mats[0])
pari("K = matkerint(M - matid(128)); Gf = mattranspose(K)*Gi*K; Dg = denominator(Gf); Gz = Gf*Dg; Ul = qflllgram(Gz); Gz = mattranspose(Ul)*Gz*Ul")
d=64; pari.set_real_precision(60); C=pari("round(qfcholesky(Gz)*10^12)")
A=IntegerMatrix.from_matrix([[int(C[j][i]) for i in range(d)] for j in range(d)]); U=IntegerMatrix.identity(d)
Mg=GSO.Mat(A,U=U); Mg.update_gso(); LLL.Reduction(Mg)(); bk=BKZReduction(Mg); bk(BKZ.Param(30,max_loops=6,flags=BKZ.MAX_LOOPS))
n=0
for i in range(d):
    pari("w = K*Ul*%s~" % str([int(U[i,j]) for j in range(d)]))
    nm=pari("w~*Gi*w")
    if nm==6:
        pari("u = Gi*w"); k=0
        while int(pari("denominator(PHI^%d*u)"%k))!=1: k+=1
        print("norm 6 dual vector: pi^%d w in L, height %d, depth %d" % (k, 6*2**k, k+1)); n+=1
        if n>=5: break
