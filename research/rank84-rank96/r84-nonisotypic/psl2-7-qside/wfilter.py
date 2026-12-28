"""Filter W (rank 6, min >= 8, det 2^e 27) by the 3-adic conditions from L:
(a) D(W)_3 = (Z/3)^3 (W ⊗ Z_3 has Jordan 1^3 3^3), (b) min sqrt3·W^(3) >= 8, W^(3) = W + (W^#)_3 (dual condition
min sqrt3 L^# >= 16 restricted to A6 ⊗ W^(3) ⊂ L^# ∩ V_Q), (c) W^(3) ⊗ Z_3 ≅ (1/3)(W ⊗ Z_3) up to scaling, i.e. 3-modular.
Prints the 2-part of D(W) for the survivors."""
import sys, json, collections, cypari2
pari = cypari2.Pari()
def v(x, p):
    c = 0
    while x % p == 0: x //= p; c += 1
    return c
def w3(G):
    n = int(pari.matsize(G)[0]); Gi = G**-1
    # (W^#)_3: vectors of W^# with 3-power denominators: 2^a * W^# ∩ ... take 2^big * W^# + W
    d = int(pari.denominator(Gi)); d2 = 2**v(d, 2)
    B = pari.matconcat([pari.matid(n), d2*Gi]); den = pari.denominator(B)
    H = pari.mathnf(B*den)/den
    return H.mattranspose()*G*H
out = []
for e in sys.argv[1:]:
    Ws = json.load(open(f'data_wenum/W_D{27*2**int(e)}_m8_n6.json'))
    stats = collections.Counter()
    for W in Ws:
        G = pari.matrix(6, 6, [x for r in W for x in r])
        snf = [int(x) for x in pari.matsnf(G)]
        s3 = sorted(v(x, 3) for x in snf if x % 3 == 0)
        if s3 != [1, 1, 1]: stats['3-part'] += 1; continue
        G3 = 3*w3(G)
        if pari.denominator(G3) != 1: stats['G3 nonintegral'] += 1; continue
        if int(pari.qfminim(G3, 7, 0)[0]) > 0: stats['dual short'] += 1; continue
        s2 = collections.Counter(v(x, 2) for x in snf if x % 2 == 0)
        stats['ok'] += 1; out.append(dict(e=int(e), W=W, D2=dict(sorted(s2.items())), even=all(W[i][i] % 2 == 0 for i in range(6))))
    print('e =', e, dict(stats))
    print('  D(W)_2 shapes of survivors:', collections.Counter(str(o['D2']) + (' even' if o['even'] else ' odd') for o in out if o['e'] == int(e)))
json.dump(out, open('data_wenum/W_survivors.json', 'w'))
