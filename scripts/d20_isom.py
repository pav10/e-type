#!/usr/bin/env python3
"""O_K-isometry tests over Q(sqrt-5) (t = 0): structures (G, J) and (G', J') are O_K-isometric iff qfisom maps
[G, G J] to [G', G' J'] (an isometry of G commuting with J); conjugate structure = (G, -J).
usage: d20_isom.py brick leech_a leech_b"""
import sys, os, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from etype.search import *
b, la, lb = map(int, sys.argv[1:4])
leech = load("leech_d20.json"); B = json.load(open(os.path.join(RES, "bricks_d20_m4.json")))[b]
A, JA = pari(B["G"]), pari(B["J"])
def iso(G1, J1, G2, J2):
    U = pari.qfisom([G1, G1 * J1], [G2, G2 * J2])
    if U == 0: return None
    assert pari.mattranspose(U) * G2 * U == G1 and U * J1 == J2 * U
    return U
Pa, Pb = leech[la], leech[lb]
print("Leech %d ~ Leech %d:" % (la, lb), iso(Pa["G"], Pa["J"], Pb["G"], Pb["J"]) is not None)
print("Leech %d ~ conj(Leech %d):" % (la, lb), iso(Pa["G"], Pa["J"], Pb["G"], -Pb["J"]) is not None)
print("brick %d ~ conj(brick %d):" % (b, b), iso(A, JA, A, -JA) is not None)
