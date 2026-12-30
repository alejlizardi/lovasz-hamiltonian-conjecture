"""Control of the column counts of Section 7 (|P| >= 3): evaluates (N1)-(N5) from their definitions,
with the extra condition for the pair F in (N1) at the levels with A not empty.
A control only; the inequalities are proved in the text.   usage: python counts.py <largest a>"""
import sys
from itertools import combinations
from math import ceil

J1 = [0, 1, 2, 4, 8, 17, 29]
def J(M):
    v = len([p for p in M if p > 2])
    return 0 if not M else (2 * J1[v] + 1 if 2 in M else J1[v])
def primes(n):
    r, p = [], 2
    while n > 1:
        if n % p == 0:
            r.append(p)
            while n % p == 0: n //= p
        p += 1
    return r
def ppart(a, p):
    r = 1
    while a % p == 0: a //= p; r *= p
    return r
def subsets(s):
    for k in range(len(s) + 1):
        yield from combinations(s, k)
def prod(it):
    r = 1
    for x in it: r *= x
    return r

checked = bad = 0
slack = None
def need(name, small, big, *info):
    global checked, bad, slack
    checked += 1
    s = big - small
    if slack is None or s < slack[0]: slack = (s, name) + info
    if s < 0:
        bad += 1
        if bad < 20: print('VIOLATED', name, small, big, info)

for a in range(30, int(sys.argv[1]) + 1):
    pr = primes(a)
    for P in subsets(pr):
        if len(P) < 3: continue
        ap = {p: ppart(a, p) for p in P}
        aP = prod(ap.values())
        for N in subsets(P):
            if not N: continue
            aN = prod(ap[p] for p in N)
            nu0 = prod(N)
            astar = aN
            while astar < 4: astar += aN
            rest = [p for p in P if p not in N]
            for C in subsets(rest):
                Co = [p for p in C if p > 2]
                if not Co: JJ, q = 0, 1
                elif len(Co) == 1: JJ, q = 1, (3 if N == (2,) else 2)
                else:
                    JJ = J1[len([p for p in N + C if p > 2])]
                    q = 2 + ceil(2 * JJ / (nu0 - 1))
                # L = K_1
                if set(N) | set(C) == set(P) and all(ap[p] > 2 for p in N):
                    kap = max(ap[p] - 1 for p in N)
                    u = (q - 1) * astar + 3 if q > 1 else max(kap - 1, 3)
                    if aN < a: need('N5', u + aN, a - 2 - (2 if 2 in C else 0), a, P, N, C)
                    else: need('N5', u + 2, a // min(ap.values()), a, P, N, C)
                # L != K_1: all Lambda with prime divisors in P, up to q+1 (larger ones behave as q+1)
                for Lam in range(2, q + 3):
                    if any(p not in P for p in primes(Lam)) and Lam < q + 1: continue
                    e = 0 if not Co else max(0, ceil((q + 1) / Lam) - 1)
                    Z = e * astar + 2
                    big = Lam >= q + 1
                    for A2 in subsets(P):
                        for A3 in subsets([p for p in P if p not in A2]):
                            A = A2 + A3
                            if 2 in C and 2 in A: continue
                            if any(ap[p] < 3 for p in A3): continue
                            if A and not big and Lam % prod(p * p for p in A): continue
                            if not A and big and False: continue
                            J2 = J(A2)
                            for beta in ((0, 2) if 2 in C else (0,)):
                                for par in ((0, 1) if 2 in C and beta == 0 else (0,)):
                                    if A3: d = 6 if (3 in A3 and max(ap[p] for p in A3) == ap[3]) else 4
                                    elif A2: d = 6 + J2 if par else (4 + J2 if J2 <= 3 else max(8, J2 + 1))
                                    else: d = 4 if par else 2
                                    dd = d + 1
                                    om = a - beta - dd - Z - 3
                                    lower = big or (A and Lam > prod(p * p for p in A)) or not A
                                    lowA = big or any(Lam % (p * p) == 0 and Lam // (p * p) >= (prod(x * x for x in A) if A else 2) for p in P)
                                    if lowA: need('N1', 1 + a // 2, om, a, P, N, C, Lam, A2, A3)
                                    if lowA and A and 2 in C: need('N1F', max(max(ap[p] for p in A), 4 + J2), om - 3, a, P, N, C, Lam, A2, A3)
                                    if not lowA and lower: need('N1a', 5, om, a, P, N, C, Lam)
                                    aA3 = prod(ap[p] for p in A3)
                                    far = a - beta - Z - 4
                                    if A3:
                                        need('N3', 1 + a // 2, far, a, P, A2, A3)
                                        if aA3 == 3: need('N3-3', 10 + 3 * J2, far, a, P, A2, A3)
                                        if aA3 == 4: need('N3-4', 9 + 4 * J2, far, a, P, A2, A3)
                                    if big and aP == a and all(x > 2 for x in ap.values()) and 2 not in C:
                                        need('N2', 1 + a - a // min(ap.values()), om, a, P)
                                    if aN < a: need('N4', beta + dd + 3 + e * astar + aN, a, a, P, N, C, Lam, A2, A3)
                                    else:
                                        need('N4a', dd + 2, a // 2, a, P)
                                        if ap.get(2, 4) >= 4: need('N4b', dd + 2, a // max(ap.values()), a, P)
print('inequalities checked: %d  violated: %d  least slack: %s   COMPLETE' % (checked, bad, slack))
