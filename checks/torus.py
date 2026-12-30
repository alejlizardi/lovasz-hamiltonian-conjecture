"""Finite check used in proof/odd-primes.pdf, Lemma 3.2: the three base cycles on C_3 x C_5 and C_5 x C_3.
Checks that each word is a Hamiltonian cycle with the stated winding numbers and with properties (1)-(4), and that it
has a row cut and a column cut where two new rows or columns can be inserted.  The insertion itself is proved in the
text and is not carried out here.   usage: python torus.py"""
from itertools import product

STEP = {'R': (1, 0), 'L': (-1, 0), 'U': (0, 1), 'D': (0, -1)}

def edges(word, P, Q):
    """directed edges as (kind, position, sign); position = tail for R,U and head for L,D"""
    x = y = 0
    out, seen = [], []
    for w in word:
        dx, dy = STEP[w]
        seen.append((x, y))
        nx, ny = (x + dx) % P, (y + dy) % Q
        out.append(('t' if dx else 's', (x, y) if w in 'RU' else (nx, ny), 1 if w in 'RU' else -1))
        x, y = nx, ny
    assert (x, y) == (0, 0) and len(set(seen)) == P * Q == len(word)
    return out

def winding(E, P, Q):
    a = sum(s for k, _, s in E if k == 't')
    b = sum(s for k, _, s in E if k == 's')
    assert a % P == 0 and b % Q == 0
    return a // P, b // Q

def props(E, P, Q):
    s = {p for k, p, _ in E if k == 's'}
    t = {p for k, p, _ in E if k == 't'}
    p1 = {l for l, _ in s} == set(range(P)) and {j for _, j in s} == set(range(Q))
    # (2): A1 meets every row, A2 every column, disjoint: bipartite matching of rows and columns to positions
    nodes = [('r', j) for j in range(Q)] + [('c', l) for l in range(P)]
    opt = {n: [p for p in t if (p[1] == n[1] if n[0] == 'r' else p[0] == n[1])] for n in nodes}
    used = {}
    def aug(n, vis):
        for p in opt[n]:
            if p in vis: continue
            vis.add(p)
            if p not in used or aug(used[p], vis):
                used[p] = n
                return True
        return False
    p2 = all(aug(n, set()) for n in nodes)
    # (3): two positions can be left out such that the others still meet all rows and columns
    def covers(Z): return {l for l, _ in Z} == set(range(P)) and {j for _, j in Z} == set(range(Q))
    p3 = any(covers(t - {u, v}) for u in t for v in t if u < v)
    p4 = any(((l + 1) % P, j) in t for l, j in t) and any((l, (j + 1) % Q) in t for l, j in t)
    # cuts for the insertion steps
    row = any(1 <= len([1 for l, j in s if j == j0]) < P for j0 in range(Q))
    col = any(1 <= len([1 for l, j in t if l == l0]) < Q for l0 in range(P))
    return p1, p2, p3, p4, row, col

base = {(3, 5): [('RRURRURRURRULLU', (2, 1)), ('RRURRULLUULDLUU', (0, 1))],
        (5, 3): [('RRRRURRURDRURRU', (2, 1))]}
for (P, Q), lst in base.items():
    for w, (x, y) in lst:
        E = edges(w, P, Q)
        a, b = winding(E, P, Q)
        assert (abs(a), abs(b)) == (x, y), (w, a, b)
        assert all(props(E, P, Q)), (w, props(E, P, Q))
        print('C_%d x C_%d  %s  winding %s  properties (1)-(4) and cuts: ok' % (P, Q, w, (a, b)))
print('COMPLETE')
