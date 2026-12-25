#!/usr/bin/env python3
"""Quick upper bounds for min(L), min(L*) of a lattice given by a JSON file with key G (Gram matrix): BKZ (fpylll) on L and
on L* (Gram = G^-1, scaled to integers).  Prints exact norms of the shortest vectors found (upper bounds only) and the
product.  usage: r80g_quick.py file.json [block]"""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r92_common import pari, setmat, getmat, bkz_vectors
from fractions import Fraction as Fr
D = json.load(open(sys.argv[1])); block = int(sys.argv[2]) if len(sys.argv) > 2 else 20
setmat("G0", D["G"]); pari("Gi = G0^-1; dd = denominator(Gi); Gd = Gi * dd")
print("det", pari("factor(matdet(G0))"), " level-ish denominator of G^-1:", pari("dd"))
v = bkz_vectors(D["G"], block=block)
vd = bkz_vectors(getmat("Gd"), block=block)
m = v[0][0]; md = Fr(vd[0][0], int(pari("dd")))
print("min L <=", m, " min L* <=", md, "=", float(md), " product <=", float(m * md))
