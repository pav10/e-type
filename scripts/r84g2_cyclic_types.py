#!/usr/bin/env python3
"""r84g2: admissible characteristic polynomials of single isometries of the rank-84 target.

L even 3-modular, rank 84, min 16.  An isometry x of order n has V = sum_{d | n} U_d,
U_d = ker Phi_d(x), dim U_d = mult_d * phi(d).  Necessary conditions tested:
  * prime-order powers (prime-orders84.md, two84.md, three84.md, fixed-spaces.md):
      p = 2: fixed dim 0 or min(f, 84-f) in {36, 38..42};  p = 3: 0 or 22..48;  p = 7: 0 or 12;
      p = 11: 4;  p = 5, 13, ...: impossible;  p = 43: 0 (handled by results/r84g2_order43.md for
      composite orders: only 43, 86, 129, 172, 258, ... with V a Q(zeta)-space).
  * the cyclic glue test (results/r84g2_glue.md, Lemma G for H = <y>, every power y of x).
  * faithfulness: lcm{d : mult_d > 0} = n.
Output: for every order n whose prime divisors lie in {2,3,7,11} (and prime powers 2^a <= 128,
3^b <= 81, 7^c <= 49, 11) the number of admissible multiplicity vectors (capped), written to
results/r84g2_cyclic_types.json, and the list of impossible orders.
Floating point is used only in the glue test, with a margin of 1e-6 in the natural logarithm (the
Hermite constant bound is rounded upward: pi is replaced by 3.14159).
"""
import json
import math
import sys
import time
TLIM = 60
from functools import lru_cache

N = 84


def phi(n):
    r, m, p = n, n, 2
    while p * p <= m:
        if m % p == 0:
            while m % p == 0:
                m //= p
            r -= r // p
        p += 1
    if m > 1:
        r -= r // m
    return r


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def primes_of(n):
    ps, m, p = [], n, 2
    while p * p <= m:
        if m % p == 0:
            ps.append(p)
            while m % p == 0:
                m //= p
        p += 1
    if m > 1:
        ps.append(m)
    return ps


def vp(n, p):
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def allow(p, f):
    if f == N:
        return True
    if p == 2:
        return f == 0 or min(f, N - f) in (36, 38, 39, 40, 41, 42)
    if p == 3:
        return f == 0 or 22 <= f <= 48
    if p == 7:
        return f in (0, 12)
    if p == 11:
        return f == 4
    return False


@lru_cache(None)
def loggamma(d):
    exact = {1: 0.0, 2: math.log(4 / 3) / 2, 3: math.log(2) / 3, 4: math.log(2) / 2, 5: math.log(8) / 5,
             6: math.log(64 / 3) / 6, 7: math.log(64) / 7, 8: math.log(2), 24: math.log(4)}
    if d in exact:
        return exact[d]
    return math.log(2 / 3.14159) + 2 / d * math.lgamma(2 + d / 2)


@lru_cache(None)
def lowerloga(d):
    return d * (math.log(16) - loggamma(d)) - (d // 2) * math.log(3)


def glue_ok(n, mult):
    """mult: dict d -> multiplicity (d | n).  Lemma G for every cyclic subgroup <x^(n/t)>."""
    for t in divisors(n):
        if t == 1:
            continue
        mp = {}
        for d, m in mult.items():
            if m == 0:
                continue
            e = d // math.gcd(d, n // t)
            mp[e] = mp.get(e, 0) + m * phi(d) // phi(e)
        comps = sorted(mp)
        if len(comps) < 2:
            continue
        first, rest = comps[0], comps[1:]
        for mask in range(1 << len(rest)):
            sub = [first] + [rest[i] for i in range(len(rest)) if mask >> i & 1]
            if len(sub) == len(comps):
                continue
            W = [e for e in comps if e not in sub]
            dU = sum(mp[e] * phi(e) for e in sub)
            lo = max(lowerloga(dU), lowerloga(N - dU))
            if lo <= 0:
                continue
            up = 0.0
            for p in primes_of(t):
                v = vp(t, p)
                k = t // p ** v
                for m in divisors(k):
                    am = sum(mp[e] * phi(e) for e in sub if e // p ** vp(e, p) == m) // phi(m)
                    bm = sum(mp[e] * phi(e) for e in W if e // p ** vp(e, p) == m) // phi(m)
                    up += v * phi(m) * min(am, bm) * math.log(p)
            if up < lo - 1e-6:
                return False
    return True


def lcm(a, b):
    return a * b // math.gcd(a, b)


def enumerate_types(n, cap):
    divs = divisors(n)
    ps = primes_of(n)
    divs.sort(key=lambda d: -phi(d))
    # fixed space of x^(n/p) is sum of U_d with d | n/p
    sols, count = [], 0
    mult = {}

    t0 = time.time()

    def rec(i, rem, fix, mov, l):
        nonlocal count
        if count >= cap:
            return
        if time.time() - t0 > TLIM:
            raise TimeoutError
        if rem == 0:
            if l != n:
                return
            for j, p in enumerate(ps):
                if mov[j] == 0 or not allow(p, fix[j]):
                    return
            if glue_ok(n, mult):
                count += 1
                if len(sols) < 50:
                    sols.append({d: m for d, m in mult.items() if m})
            return
        if i == len(divs):
            return
        d = divs[i]
        f = phi(d)
        for k in range(rem // f, -1, -1):
            nf, nm = list(fix), list(mov)
            ok = True
            if k:
                for j, p in enumerate(ps):
                    if (n // p) % d == 0:
                        nf[j] += k * f
                    else:
                        nm[j] += k * f
                    if nm[j] and not any(allow(p, a) and a != N for a in range(nf[j], N - nm[j] + 1)):
                        ok = False
                        break
            if not ok:
                continue
            mult[d] = k
            rec(i + 1, rem - k * f, nf, nm, lcm(l, d) if k else l)
            mult[d] = 0

    try:
        rec(0, N, [0] * len(ps), [0] * len(ps), 1)
    except TimeoutError:
        return None, sols
    return count, sols


def main():
    cap = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    orders = sorted({2 ** a * 3 ** b * 7 ** c * 11 ** e
                     for a in range(8) for b in range(5) for c in range(3) for e in range(2)} - {1})
    out, impossible = {}, []
    for n in orders:
        # quick faithfulness bound: sum over prime powers q || n of phi(q) <= 84
        if sum(phi(p ** vp(n, p)) for p in primes_of(n)) > N:
            continue
        if any(n % m == 0 for m in impossible):
            out[n] = {"count": 0, "examples": [], "reason": "multiple of an impossible order"}
            continue
        cnt, sols = enumerate_types(n, cap)
        if cnt is None:
            out[n] = {"count": "undecided (time limit %ds)" % TLIM, "examples": []}
            print(n, "undecided", flush=True)
            continue
        out[n] = {"count": cnt if cnt < cap else ">=%d" % cap, "examples": [{str(k): v for k, v in s.items()} for s in sols[:5]]}
        if cnt == 0:
            impossible.append(n)
        out[n]["count"] = cnt if cnt < cap else ">=%d" % cap
        print(n, out[n]["count"], out[n]["examples"][:1], flush=True)
    minimal = [m for m in impossible if not any(m % k == 0 and k != m for k in impossible)]
    res = {"cap": cap, "impossible_orders_minimal": minimal, "types": out}
    print("minimal impossible orders:", minimal)
    json.dump(res, open("results/r84g2_cyclic_types.json", "w"), indent=1)
    print("impossible orders:", impossible)


if __name__ == "__main__":
    main()
