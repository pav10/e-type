import ast, collections, math, sys
sys.path.insert(0, '/home/user/e-type/scripts')
CE = {9: 0.05900, 10: 0.05804, 11: 0.05932, 12: 0.06279, 13: 0.06870, 14: 0.07750, 15: 0.08999, 16: 0.10738, 17: 0.13150, 18: 0.16503, 19: 0.21202, 20: 0.27855, 21: 0.37389, 22: 0.51231, 23: 0.71601, 25: 1.48001, 26: 2.18614, 27: 3.28537, 28: 5.02059, 29: 7.79782, 30: 12.30390, 31: 19.71397, 32: 32.06222}
EX = {1: 1, 2: 4/3, 3: 2, 4: 4, 5: 8, 6: 64/3, 7: 64, 8: 256}
def g2(n):
    if n in EX: return EX[n] ** (2 / n)
    if n == 24: return 16.0
    return (4 * (CE[n] + 1e-5) ** (2 / n)) ** 2
if __name__ == '__main__':
    C = collections.Counter(); K = collections.Counter(); best = {}
    survivors = []
    for line in open('results/a7_glue_rank.txt'):
        i, t, out = line.strip().split('|', 2); out = ast.literal_eval(out)
        C[t] += 1; bb = 1e99; arg = None
        for S, d, c, res in out:
            if d > 32: continue
            logH = sum(kp * min(tq, d) * math.log(p) for p, kp, tq in res)
            b = g2(d) * math.exp(2 * logH / d)
            if b < bb: bb, arg = b, (S, d, c, res)
        if bb < 64.8: K[t] += 1
        else: survivors.append((int(i), t, bb, arg))
    for t in C: print(C[t], 'killed', K[t], t)
    print('total killed', sum(K.values()), 'of', sum(C.values()))
    import json; json.dump(survivors, open('results/a7_glue_rank_survivors.json', 'w'))
