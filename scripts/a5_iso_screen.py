#!/usr/bin/env python3
"""Route A, step A5a: apply Theorem M (gap/a5_iso.g) to the ISO lines.
For an H-isotypic component with W globally irreducible, Schur index 1, K = Q or imaginary quadratic:
   64.8 / c_S^2 <= min(L_S) min(L_S^#) <= (R/[K:K0]^2) gamma_{dW}^2 gamma_{rank N}^2,  R = |d_K| (1 for Q), [K:K0] = 2 for IQ,
   rank_Z N = m [K:Q].   Kill if the right side is smaller.  (gamma: rigorous upper bounds, scripts/aut_types.gamma_ub.)
Lines carrying FUS|... (from candidate subgroups with all possible class fusions) kill only if every fusion kills.
Usage: python3 scripts/a5_iso_screen.py ISOFILE [ISOFILE ...]"""
import sys, os, json
from collections import defaultdict
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from aut_types import gamma_ub
TARGET = 64.8

# constituents proved globally irreducible by explicit Z-span computations (overrides the character-theoretic test)
OVERRIDE = {("2.U4(2)", "8:2:IQ:3"): "gap/a5_e8span.g: Z-span of 2.U4(2) on E8 = End_{Z[omega]}(E8)"}

def comp_kill(tok, H=None):
    dW, e, kt, dK, m, glob, cS, schur = tok.split(":")
    if (H, ":".join([dW, e, kt, dK])) in OVERRIDE: glob, schur = "true", "1"
    dW, e, m, cS, schur = int(dW), int(e), int(m), int(cS), int(schur)
    if glob != "true" or schur != 1 or kt not in ("Q", "IQ"): return None
    R, k = (1, 1) if kt == "Q" else (int(dK), 2)
    rhs = R / k ** 2 * gamma_ub(dW) ** 2 * gamma_ub(m * e) ** 2
    if rhs * cS * cS < TARGET * (1 - 1e-12): return dict(dW=dW, K=kt + ("" if kt == "Q" else dK), m=m, c=cS, bound=round(rhs, 3))
    return None

def main(files):
    kill = {}; fusgroups = defaultdict(lambda: defaultdict(list)); seen = set()
    for fn in files:
        for line in open(fn).read().split("\n"):
            f = line.split("|")
            if f[0] == "END": seen.add(int(f[1]))
            if f[0] == "ISO":
                i = int(f[1])
                for tok in f[4].split(";"):
                    if tok and (k := comp_kill(tok, f[3])) and i not in kill: kill[i] = dict(H=f[3], path=f[2], **k)
            if f[0] == "FUS":                       # FUS|idx|H|fusion#|tokens
                i = int(f[1]); ks = [comp_kill(t, f[2]) for t in f[4].split(";") if t]
                fusgroups[i][f[2]].append(next((k for k in ks if k), None))
    for i, hs in fusgroups.items():
        for H, lst in hs.items():
            if lst and all(lst) and i not in kill: kill[i] = dict(H=H, path="all %d fusions" % len(lst), **lst[0])
    return kill, seen

if __name__ == "__main__":
    kill, seen = main(sys.argv[1:])
    L = json.load(open("research/rank84-rank96/routeA/a5_left136.json"))
    print(f"processed {len(seen)}; killed {len(kill)} of {len(L)}")
    from collections import Counter
    print(Counter((t, ch) for i, t, c, ch in L if i not in kill).most_common())
    for i, k in list(kill.items())[:5]: print(i, k)
