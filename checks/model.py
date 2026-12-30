"""Voltage-graph model of the graphs H\\G used in the proof (Section 4 of proof/main.pdf).

L is a finite abelian group with an automorphism sigma.  The rows are a path b_0..b_{n-1}; each row
has a columns; the edge e_i = (b_{i-1}, b_i) carries a voltage m_i in L.  Points of the full cover are
(c, i, x), c in L, and
    (c, i, x) s = (c, i, x+1)               for x < a-1,
    (c, i, a-1) s = (c + r_i, i, 0),
    (c, i-1, x) t_i = (c + phi_i(x), i, x),  phi_i(x) = sum_{k<x} sigma^k m_i .
A 2-factor of H\\G is stored through its full preimage, so a switch at level H switches a whole
H-orbit of squares.  Nothing is assumed: every switch checks that the edges it removes are there and
that the value of the square lies in H, and `ham` walks the cycle.
"""
import itertools
import numpy as np


class Module:
    """Direct sum of indecomposables ('F', p, k): F_p[T]/(T^k), sigma = 1+T, and
    ('Z', p, e, u): Z/p^e with sigma = multiplication by u (u = 1 mod p)."""

    def __init__(self, parts):
        self.parts = parts
        self.mod = []
        blocks = []
        for q in parts:
            if q[0] == 'F':
                _, p, k = q
                M = np.eye(k, dtype=np.int64)
                for i in range(k - 1):
                    M[i + 1, i] = 1          # T sends v_i to v_{i+1}
                self.mod += [p] * k
            else:
                _, p, e, u = q
                M = np.array([[u]], dtype=np.int64)
                self.mod += [p ** e]
            blocks.append(M)
        d = len(self.mod)
        self.d = d
        self.modv = np.array(self.mod, dtype=np.int64)
        S = np.zeros((d, d), dtype=np.int64)
        at = 0
        for M in blocks:
            k = M.shape[0]
            S[at:at + k, at:at + k] = M
            at += k
        self.S = S
        self.size = int(np.prod(self.modv)) if d else 1
        self.w = np.array([int(np.prod(self.modv[i + 1:])) for i in range(d)], dtype=np.int64)
        self.vecs = np.array(list(itertools.product(*[range(m) for m in self.mod])), dtype=np.int64).reshape(self.size, d)
        self.primes = sorted({q[1] for q in parts})

    def idx(self, v):
        return int((np.asarray(v) % self.modv) @ self.w)

    def v(self, i):
        return self.vecs[i]

    def add(self, i, j):
        return self.idx(self.vecs[i] + self.vecs[j])

    def mul(self, n, i):
        return self.idx(n * self.vecs[i])

    def sig(self, i, x=1):
        v = self.vecs[i]
        for _ in range(x):
            v = (self.S @ v) % self.modv
        return self.idx(v)

    def shift(self, arr, i):
        """indices of arr + i"""
        return ((self.vecs[arr] + self.vecs[i]) % self.modv) @ self.w

    def span(self, gens):
        H = np.array([0], dtype=np.int64)
        seen = np.zeros(self.size, dtype=bool)
        seen[0] = True
        for g in gens:
            if seen[g]:
                continue
            new = [H]
            cur = H
            while True:
                cur = self.shift(cur, g)
                if seen[cur[0]]:
                    break
                seen[cur] = True
                new.append(cur)
            H = np.concatenate(new)
        return Sub(self, H, seen)

    def ppart(self, i, p):
        v = self.vecs[i].copy()
        for j, m in enumerate(self.mod):
            if m % p:
                v[j] = 0
        return self.idx(v)


class Sub:
    def __init__(self, M, el, mask):
        self.M, self.el, self.mask = M, el, mask
        self.n = len(el)

    def __contains__(self, i):
        return bool(self.mask[i])

    def plus(self, gens):
        return self.M.span(list(basis(self)) + list(gens))

    def p(self, p):
        """number of elements of p-power order"""
        n, r = self.n, 1
        while n % p == 0:
            n //= p
            r *= p
        return r

    def __eq__(self, o):
        return self.n == o.n and bool((self.mask == o.mask).all())


def basis(H):
    """some generators of H"""
    if hasattr(H, '_b'):
        return H._b
    M = H.M
    gens, cur = [], M.span([])
    for e in H.el:
        if not cur.mask[e]:
            gens.append(int(e))
            cur = M.span(gens)
            if cur.n == H.n:
                break
    H._b = gens
    return gens


class Bad(Exception):
    pass


class Cover:
    def __init__(self, M, a, m, r0):
        """m: list of voltages m_1..m_{n-1} (indices into M); r0: voltage of s^a in row 0 (sigma-fixed)"""
        self.M, self.a, self.n = M, a, len(m) + 1
        self.m = [None] + list(m)
        n = self.n
        self.mu = [None] + [[M.sig(mi, x) for x in range(a)] for mi in m]
        for i in range(1, n):
            if M.sig(self.mu[i][a - 1]) != self.mu[i][0]:
                raise ValueError('sigma^a != 1')
        self.phi = [None]
        self.r = [r0]
        for i in range(1, n):
            ph = [0]
            for x in range(a):
                ph.append(M.add(ph[-1], self.mu[i][x]))
            self.phi.append(ph)
            # g_i s^a = (row i-1 closed up) : c + phi(a) ... r_i = r_{i-1} - phi_i(a)
            self.r.append(M.add(self.r[-1], M.mul(-1, ph[a])))
        assert all(M.sig(r) == r for r in self.r)
        L = M.size
        allc = np.arange(L)
        self.s = np.ones((n, a, L), dtype=bool)       # s-edge x of row i at c
        self.l = np.zeros((n, a, L), dtype=bool)      # label edge of e_i at (c,i-1,x)
        self.shp = [None] + [[M.shift(allc, self.phi[i][x]) for x in range(a)] for i in range(1, n)]
        self.shm = [None] + [[M.shift(allc, M.mul(-1, self.phi[i][x])) for x in range(a)] for i in range(1, n)]
        self.rp = [M.shift(allc, r) for r in self.r]
        self.rm = [M.shift(allc, M.mul(-1, r)) for r in self.r]
        self.switches = 0

    # --- squares
    def value(self, i, x):
        return self.mu[i][x % self.a]

    def switch(self, i, c, x, H, back=False):
        """switch E^i_x in the copy c (named on row i-1) of H\\G; columns 0 <= x < a-1, or x = a-1"""
        M, a = self.M, self.a
        if self.value(i, x) not in H:
            raise Bad('square open %s %s' % (i, x))
        cs = M.shift(H.el, c)
        x1 = (x + 1) % a
        cs1 = self.rp[i - 1][cs] if x == a - 1 else cs
        up = self.shp[i][x][cs]
        if back:
            if self.s[i - 1, x, cs].any() or self.s[i, x, up].any() or not self.l[i, x, cs].all() or not self.l[i, x1, cs1].all():
                raise Bad('switch back impossible %s %s' % (i, x))
            self.s[i - 1, x, cs] = True
            self.s[i, x, up] = True
            self.l[i, x, cs] = False
            self.l[i, x1, cs1] = False
        else:
            if not self.s[i - 1, x, cs].all() or not self.s[i, x, up].all() or self.l[i, x, cs].any() or self.l[i, x1, cs1].any():
                raise Bad('edges missing at square %s %s' % (i, x))
            self.s[i - 1, x, cs] = False
            self.s[i, x, up] = False
            self.l[i, x, cs] = True
            self.l[i, x1, cs1] = True
        self.switches += 1

    # --- walking
    def nbr(self, c, i, x):
        a, out = self.a, []
        if self.s[i, x, c]:
            out.append((int(self.rp[i][c]) if x == a - 1 else c, i, (x + 1) % a, 1))
        y = (x - 1) % a
        d = int(self.rm[i][c]) if x == 0 else c
        if self.s[i, y, d]:
            out.append((d, i, y, -1))
        if i + 1 < self.n and self.l[i + 1, x, c]:
            out.append((int(self.shp[i + 1][x][c]), i + 1, x, 0))
        if i > 0:
            d = int(self.shm[i][x][c])
            if self.l[i, x, d]:
                out.append((d, i - 1, x, 0))
        if len(out) != 2:
            raise Bad('degree %d at %s' % (len(out), (c, i, x)))
        return out

    def walk(self, start, H):
        """walk from `start` until the H-orbit of the start returns; (length, end point, first step)"""
        M = self.M
        nb = self.nbr(*start)
        cur, first = nb[0][:3], nb[0]
        prev, n = start, 1
        c0, i0, x0 = start
        neg = M.mul(-1, c0)
        while True:
            if cur[1] == i0 and cur[2] == x0 and M.add(cur[0], neg) in H:
                return n, M.add(cur[0], neg), first, prev
            u, v = self.nbr(*cur)
            u, v = u[:3], v[:3]
            nxt = v if u == prev else u
            prev, cur = cur, nxt
            n += 1

    def ham(self, H):
        """product (normalised so that row 0 is passed in the direction of s) of the Hamiltonian cycle of H\\G"""
        M = self.M
        i0 = 0
        for x in range(self.a):
            if self.s[i0, x, 0]:
                break
        n, pr, first, _ = self.walk((0, i0, x), H)
        if n != self.n * self.a * (M.size // H.n):
            raise Bad('not Hamiltonian: %d of %d' % (n, self.n * self.a * (M.size // H.n)))
        return pr if first[3] == 1 else M.mul(-1, pr)

    def labels(self, H):
        """cycle labels of all points of H\\G, as an array over the full cover"""
        M = self.M
        lab = -np.ones((self.n, self.a, M.size), dtype=np.int64)
        k = 0
        for i in range(self.n):
            for x in range(self.a):
                for c in np.nonzero(lab[i, x] < 0)[0]:
                    if lab[i, x, c] >= 0:
                        continue
                    start = (int(c), i, x)
                    nb = self.nbr(*start)
                    prev, cur = start, nb[0][:3]
                    lab[i, x, M.shift(H.el, int(c))] = k
                    while lab[cur[1], cur[2], cur[0]] < 0:
                        lab[cur[1], cur[2], M.shift(H.el, cur[0])] = k
                        u, v = self.nbr(*cur)
                        u, v = u[:3], v[:3]
                        nxt = v if u == prev else u
                        prev, cur = cur, nxt
                    k += 1
        return lab, k

    def join(self, H, squares, back=False):
        """join all cycles of the 2-factor of H\\G with some of the given squares (i, c, x)"""
        lab, k = self.labels(H)
        par = list(range(k))

        def f(u):
            while par[u] != u:
                u = par[u]
            return u
        used = 0
        for (i, c, x) in squares:
            if k == 1:
                break
            u = f(lab[i - 1, x, c])
            v = f(lab[i, x, self.shp[i][x][c]])
            if back:       # the two label edges of a switched square
                u = f(lab[i - 1, x, c])
                x1 = (x + 1) % self.a
                c1 = int(self.rp[i - 1][c]) if x == self.a - 1 else c
                v = f(lab[i - 1, x1, c1])
            if u != v:
                self.switch(i, c, x, H, back)
                par[u] = v
                k -= 1
                used += 1
        if k != 1:
            raise Bad('could not join: %d cycles left' % k)
        return used
