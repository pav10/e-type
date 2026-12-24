"""parser for results/g72sub_feasible.txt (GAP wraps long lines)"""
import os, re
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
def rows():
    txt = open(os.path.join(ROOT, "results", "g72sub_feasible.txt")).read().replace("\\\n", "")
    txt = re.sub(r"\n(?=[ \[\]])", "", txt); out = []
    for l in txt.split("\n"):
        if l.startswith("#") or not l.strip(): continue
        a, b, p, tg, fac = [x.strip() for x in l.split(" ; ")]
        i1, o1, n1 = a.split(" ", 2); i2, o2, n2 = b.split(" ", 2)
        out.append({"i1": int(i1), "o1": int(o1), "n1": n1, "i2": int(i2), "o2": int(o2), "n2": n2, "p": int(p), "dims": eval(tg), "factors": eval(fac)})
    return out
