# bnfinit(polcyclo(m), 1) for the rank-64 ideal-lattice test (PLAN 8.36 follow-up); GRH-conditional (PARI default).
# usage: python3 r64_ideal_bnf.py m outdir
import sys, time, cypari2
pari = cypari2.Pari(); pari.allocatemem(10**9); pari.default("parisizemax", 4 * 10**9)
m = int(sys.argv[1]); out = sys.argv[2]
t = time.time()
f = pari("polcyclo(%d)" % m)
print(m, "degree", pari.poldegree(f), flush=True)
bnf = pari.bnfinit(f, 1)
print(m, "bnfinit done in %.1f s" % (time.time() - t), flush=True)
print(m, "class group", pari("(b)->b.cyc")(bnf), flush=True)
pari("(b)->writebin(\"%s/bnf_%d.bin\", b)" % (out, m))(bnf)
print("saved", flush=True)
