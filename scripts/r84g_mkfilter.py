#!/usr/bin/env python3
"""r84g: turn the screen log (gap/r84g_deg84.g output) into results/r84g_deg84_screen.txt (one line per character) and the GAP
input for gap/r84g_filter.g (ENT, ALLOW3, ALLOWANY from results/r84g_auttypes84*.txt + q = 2 types of the 3-modular target).
usage: r84g_mkfilter.py screen.log out.g"""
import sys, re, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
txt = open(sys.argv[1]).read().replace("\\\n", "").replace("\n", "")
ent = [e.strip() for e in txt.split(";;") if e.strip().startswith("@@")]
open(R + "/results/r84g_deg84_screen.txt", "w").write("\n".join(ent) + "\n")
E = []
for e in ent:
    m = re.match(r"@@(.*?) \| size (\d+) \| chi_(\d+) deg (\d+) \| field deg (\d+).*m needed (\d+)", e)
    E.append('["%s",%s,%s]' % (m.group(1), m.group(3), m.group(6)))
def types(f, qmin):
    s = set()
    for l in open(f):
        if "::" not in l: continue
        for t in l.split("::")[1].split(";"):
            mm = re.match(r"\s*(\d+)-\((\d+),(\d+)\)", t)
            if mm and int(mm.group(1)) >= qmin: s.add(tuple(map(int, mm.groups())))
    return s
import aut_types as A
A.D_ODD[0] = True
fam = A.target_family(3, 84, 42, 16, 16); t = A.Target("", 84, 3, 42, 16, 16, fam["A"], fam["B"]); t.fam = fam
a3 = types(R + "/results/r84g_auttypes84.txt", 3) | set(k[:3] for k in A.survivors(t, qs=[2]))
aany = a3 | types(R + "/results/r84g_auttypes84_all.txt", 3)
fmt = lambda s: "[" + ",".join("[%d,%d,%d]" % x for x in sorted(s)) + "]"
open(sys.argv[2], "w").write("ENT := [%s];\nALLOW3 := %s;\nALLOWANY := %s;\n" % (",\n".join(E), fmt(a3), fmt(aany)))
print(len(ent), "characters on", len(set(e.split(" |")[0] for e in ent)), "tables")
