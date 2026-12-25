# Feasibility test (PLAN 8.36): bnfinit for Q(zeta165) (K, degree 80) and its real subfield (Kplus, degree 40).
# usage: python3 r80_z165_bnf.py K|Kplus   (writes bnf_<which>.bin in the current directory)
import sys, time, cypari2
pari = cypari2.Pari(); pari.allocatemem(5*10**9)
which = sys.argv[1]
t = time.time()
f = pari("polcyclo(165)") if which == "K" else pari("polredbest(minpoly(Mod(y+y^-1, polcyclo(165,y)), x))")
print(which, "degree", pari.poldegree(f), flush=True)
bnf = pari.bnfinit(f, 1)
print(which, "bnfinit done in %.1f s" % (time.time()-t), flush=True)
print(which, "class group", pari("(b)->b.cyc")(bnf), flush=True)
pari("(b)->writebin(\"bnf_%s.bin\", b)" % which)(bnf)
