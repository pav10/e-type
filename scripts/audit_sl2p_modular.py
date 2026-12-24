#!/usr/bin/env python3
"""Audit of "all G-lattices are M.I": this needs the 18-dimensional constituent V of W to stay absolutely irreducible
mod every prime l dividing |G| (then V has one lattice up to scalars locally, and G-lattices in W = V^2 correspond to
ideals of End_G(M)).  MeatAxe on M / l M for l | p(p^2-1).   usage: audit_sl2p_modular.py p scratchdir"""
import sys, json, os, subprocess
p = int(sys.argv[1]); scr = sys.argv[2]
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
D = json.load(open(R + "/results/sl2_%d_lattice.json" % p))
f = scr + "/sl2_%d_mod.g" % p
with open(f, "w") as h:
    h.write("S0 := %s;; T0 := %s;;\n" % (json.dumps(D["S"]), json.dumps(D["T"])))
    h.write("""for l in Set(Factors(%d)) do
  m := GModuleByMats([S0 * Z(l)^0, T0 * Z(l)^0], GF(l));
  cf := MTX.CollectedFactors(m);
  Print("l = ", l, ": ", List(cf, x -> [x[1].dimension, x[2], MTX.IsAbsolutelyIrreducible(x[1]), MTX.DegreeSplittingField(x[1])]), "  [dim, mult, abs.irr, deg splitting field]\\n");
od; QUIT;\n""" % (p * (p * p - 1)))
print(subprocess.run(["gap", "-q", f], capture_output=True, text=True, timeout=3000).stdout)
