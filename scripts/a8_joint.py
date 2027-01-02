"""Route A, A8.  Usage: python3 scripts/a8_joint.py GLUE_RANK_OUT FIVE_OUT LEFT.json
Joint 5-adic split criterion (5 does not divide |G|).  For a union S of rational constituents with glue bound |H| (glue-rank lemma,
p != 5 only) and B = L cap V_S, B' = L cap V_{S^c}:  det B = 5^a |H|, det (pi_S L)^# = 5^-a |H|, det B' = 5^(32-a) |H|,
det (pi_{S^c} L)^# = 5^-(32-a) |H|, with a in A_S (sums of F_5-composition dims of V_S) and 32 - a in A_{S^c}.  All four lattices
have min >= 18 (B, B') or >= 18/5 (duals); Hermite gives the inequalities below.  Kill if no admissible a survives."""
import ast, collections, json, math, sys
sys.path.insert(0, 'scripts')
from aut_types import gamma_ub
def lg2(n): return math.log(gamma_ub(n))           # log gamma_n upper bound
def ok_side(d, logH, a):
    if d == 0: return a == 0
    return d * math.log(18) <= d * lg2(d) + logH + a * math.log(5) + 1e-9 and d * math.log(18 / 5) <= d * lg2(d) + logH - a * math.log(5) + 1e-9
def reach(parts):
    r = {0}
    for dim, m in parts: r = {x + j * dim for x in r for j in range(m + 1) if x + j * dim <= 64}
    return r
if __name__ == "__main__":
    PARTS = {}
    for l in open(sys.argv[2]):
        f = l.strip().split('|')
        if f[2] in ('div5',): continue
        PARTS[int(f[0])] = ast.literal_eval(f[3])
    C = collections.Counter(); K = collections.Counter(); left = []
    for line in open(sys.argv[1]):
        i, t, out = line.strip().split('|', 2); i = int(i)
        if i not in PARTS: continue
        C[t] += 1; P = PARTS[i]; ncons = max(p[0] for p in P)
        dead = False
        for S, d, c, res in ast.literal_eval(out):
            logH = sum(k * min(tq, d, 64 - d) * math.log(p) for p, k, tq in res)
            AS = reach([(p[1], p[2]) for p in P if p[0] in S]); AC = reach([(p[1], p[2]) for p in P if p[0] not in S])
            if not any(32 - a in AC and ok_side(d, logH, a) and ok_side(64 - d, logH, 32 - a) for a in AS): dead = True; break
        if dead: K[t] += 1
        else: left.append(i)
    for t in C: print('%5d killed %5d  %s' % (C[t], K[t], t))
    json.dump(left, open(sys.argv[3], 'w'))
    