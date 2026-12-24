#!/usr/bin/env python3
"""Audit: is the N(a) = 39 member of the SL2(13) family (rank 24, det 3^12, min 6) isometric to its rescaled dual
(i.e. 3-modular)?  PARI qfisom on LLL-reduced Gram matrices.   usage: audit_p13_modular.py"""
import json, os, cypari2
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
pari = cypari2.Pari(); pari.allocatemem(2 * 10**9)
D = json.load(open(R + "/results/sl2_13_lattice.json")); n = 24
B1 = pari.matrix(n, n, [x for r in D["B1"] for x in r]); B2 = pari.matrix(n, n, [x for r in D["B2"] for x in r])
G = 6 * B1 + B2; G = G / pari.content(G); Gd = 3 * G**-1
red = lambda A: (lambda U: pari.mattranspose(U) * A * U)(pari.qflllgram(A, 1))
G, Gd = red(G), red(Gd)
print("det", pari.matdet(G), pari.matdet(Gd), "diagonals", sorted(set(int(G[i, i]) for i in range(n))), sorted(set(int(Gd[i, i]) for i in range(n))))
iso = pari.qfisom(G, Gd)
print("isometry L -> sqrt(3) L^* found:", iso != 0)
if iso != 0: assert pari.mattranspose(iso) * G * iso == Gd or pari.mattranspose(iso) * Gd * iso == G; print("verified exactly")
