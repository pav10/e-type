#!/usr/bin/env python3
"""Route A, step A4 (research/rank84-rank96/PLAN_nonEtype.md): component kill for the extremal 5-modular lattice
(n = 64, det 5^32, min L = 18, min L^* = 18/5).

Lemma (component bound).  Let G <= Aut(L), V = Q L = V_S + V_{S^c} a G-stable splitting by rational constituents, and
z in ZG acting as c on V_S and as 0 on V_{S^c}.  Put L_S = L cap V_S (rank r).  Then
  (i)  L_S^# = pi_S(L^*)  (L_S is primitive in L),
  (ii) c L_S^# = z L^* is contained in L^* cap V_S,
so min L_S >= 18 and min L_S^# >= (18/5)/c^2, hence  min(L_S) min(L_S^#) >= 64.8 / c^2.  Since min(M) min(M^#) <= gamma_r^2
(Berge-Martinet <= Hermite), the splitting is impossible if gamma_r^2 < 64.8 / c^2.
The bound c is computed in gap/a3_cexp.g: the p-part of the least c reachable by central elements (class sums), and
c_p = 1 if the mod-p reductions of V_S and V_{S^c} share no Brauer constituent (decomposition matrix; blocks as fallback).
gamma_r: rigorous upper bounds of scripts/aut_types.py (exact r <= 8 and 24, Cohn-Elkies table, Levenshtein/Blichfeldt).

Input: the CHI lines of gap/a3_chars64.g.  Output: results/a4_screen.{json,md}.
Usage: python3 scripts/a4_screen.py FILE [FILE ...]
"""
import sys, os, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from aut_types import gamma_ub
TARGET = 324 / 5                       # min L * min L^* = 18 * 18/5

def parse(fn):
    chis, tabs, done = [], [], False
    for line in open(fn).read().replace("\\\n", "").split("\n"):          # GAP wraps long lines with a backslash
        if line.startswith("CHI|"):
            f = line.split("|")
            cons = [dict(zip(("rep", "deg", "orb", "mult", "lo", "g"), map(int, c.split(",")))) for c in f[3].split(";") if c]
            subs = []
            for x in f[5].replace("SUBS", "").strip().split(","):
                if x:
                    m, r, c = x.split(":"); subs.append((int(m), int(r), None if c == "fail" else int(c)))
            chis.append(dict(table=f[1], order=int(f[2]), cons=cons, blocks=f[4], subs=subs, brauer=f[6].replace("BRAUER", "").strip(),
                             schur_unproved=any(c["lo"] < c["g"] for c in cons)))
        elif line.startswith("TAB|"):
            f = line.split("|"); tabs.append(dict(table=f[1], order=int(f[2]), trunc="true" in f[5]))
        elif line.startswith("DONE"): done = True
    return chis, tabs, done

def screen(ch):
    best = None
    for m, r, c in ch["subs"]:
        if c is None: continue
        g2 = gamma_ub(r) ** 2
        if g2 * c * c < TARGET * (1 - 1e-12):
            marg = TARGET / (c * c) / g2
            if best is None or marg > best[3]: best = (m, r, c, marg)
    return best

def main(files):
    allch, alltab, ok = [], [], True
    for fn in files:
        c, t, d = parse(fn); allch += c; alltab += t; ok &= d
    res = []
    for ch in allch:
        k = screen(ch)
        desc = " + ".join(f"{c['mult']}x{c['deg']}" + (f"(x{c['orb']} conj)" if c['orb'] > 1 else "") for c in ch["cons"])
        res.append(dict(table=ch["table"], order=ch["order"], character=desc, killed=k is not None,
                        kill=None if k is None else dict(mask=k[0], rank=k[1], c=k[2], ratio=round(k[3], 3)),
                        isotypic=len(ch["cons"]) == 1, schur_unproved=ch["schur_unproved"],
                        cons=[[c['rep'], c['mult']] for c in ch['cons']]))
    surv = [r for r in res if not r["killed"]]
    out = dict(tables=len(alltab), complete=ok, truncated=[t["table"] for t in alltab if t["trunc"]],
               characters=len(res), killed=len(res) - len(surv), survivors=surv, killed_list=[r for r in res if r["killed"]])
    json.dump(out, open(os.path.join(HERE, "..", "results", "a4_screen.json"), "w"), indent=1)
    print(f"tables {len(alltab)} (complete run: {ok}); truncated enumerations {len(out['truncated'])}; "
          f"characters {len(res)}; killed {out['killed']}; survivors {len(surv)} "
          f"(isotypic {sum(r['isotypic'] for r in surv)})")
    for r in surv: print("  SURV", r["order"], r["table"], r["character"], "(isotypic)" if r["isotypic"] else "")
    return out

def main_maxes(fn):
    d = json.load(open(os.path.join(HERE, "..", "results", "a4_screen.json")))
    kills, done = maxes_kills(fn)
    S = d["survivors"]
    for i, s in enumerate(S, 1):
        s["maxes_done"] = i in done; s["maxes_kill"] = kills.get(i)
    left = [s for i, s in enumerate(S, 1) if i in done and i not in kills]
    d["after_maxes"] = dict(processed=len(done), killed=len([i for i in done if i in kills]), left=len(left))
    json.dump(d, open(os.path.join(HERE, "..", "results", "a4_screen.json"), "w"), indent=1)
    print(f"maxes: processed {len(done)} of {len(S)}; killed {d['after_maxes']['killed']}; left {len(left)}")
    from collections import Counter
    for (t, o), n in sorted(Counter((s['table'], s['order']) for s in left).items(), key=lambda x: -x[0][1]): print(" ", o, t, n)


def maxes_kills(fn):
    """SUB lines of gap/a3_maxes.g: survivor index -> first (path, rank, c) giving a kill; set of finished indices"""
    kills, done = {}, set()
    for line in open(fn).read().split("\n"):
        f = line.split("|")
        if f[0] == "END": done.add(int(f[1]))
        if f[0] != "SUB": continue
        i = int(f[1])
        if i in kills: continue
        for x in f[6].split(","):
            if not x: continue
            m, r, c = x.split(":")
            if c == "fail": continue
            r, c = int(r), int(c)
            if gamma_ub(r) ** 2 * c * c < TARGET * (1 - 1e-12):
                kills[i] = dict(path=f[3] or "G", H=f[4], rank=r, c=c); break
    return kills, done

if __name__ == "__main__":
    if sys.argv[1] == "--maxes": main_maxes(sys.argv[2])
    else: main(sys.argv[1:])
