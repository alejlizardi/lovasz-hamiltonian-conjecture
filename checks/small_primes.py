"""Runs the construction of the proof for |P| <= 2 (World I, Sections 5 and 6 of proof/main.pdf without Section 6.6,
and World II, Sections 4.2 and 4.3: Propositions 4.1 and 4.2) on random voltage data and walks every cycle.
Not covered: Proposition 4.1 (2) for odd n, Propositions 4.3 and 4.4, and Section 7.

This is a TEST of the text on random samples.  No step of the proof rests on it.
usage: python small_primes.py <first seed> <number of seeds> [max points] [all|parity|combined|twochange]
"""
import random
import sys
from collections import Counter
from model import Module, Cover, Bad

LIMIT = 250000


def ppart_of(a, p):
    r = 1
    while a % p == 0:
        a //= p
        r *= p
    return r


class Run:
    def __init__(self, M, a, m, r0, rng):
        self.M, self.a, self.m, self.r0, self.rng = M, a, m, r0, rng
        self.n = len(m) + 1
        self.P = M.primes
        self.ap = {p: ppart_of(a, p) for p in self.P}
        self.K = [M.span([])]
        for mi in m:
            self.K.append(self.K[-1].plus([M.sig(mi, x) for x in range(a)]))
        self.mu = [None] + [[M.sig(mi, x) for x in range(a)] for mi in m]
        self.log = Counter()
        self.kpj = {}
        for j in range(1, self.n):
            for p in self.P:
                self.kpj[j, p] = self.rank(self.K[j], self.K[j - 1], p)
        self.setC()

    def rank(self, H, K, p):
        """rank of the p-part of H/K"""
        M = self.M
        pH = K.plus([M.mul(p, b) for b in self.gens(H)])
        q, r = H.n // pH.n, 0
        while q % p == 0:
            q //= p
            r += 1
        return r

    def gens(self, H):
        from model import basis
        return basis(H)

    def setC(self):
        """the functionals f_l for the primes l with (K_1)_l cyclic, and sigma(l)"""
        M = self.M
        self.C = [p for p in self.P if self.K[1].p(p) > 1 and self.kpj[1, p] == 1]
        self.N = [p for p in self.P if self.kpj[1, p] >= 2]
        self.f, self.sigma = {}, {}
        for l in self.C:
            g = M.ppart(self.mu[1][0], l)
            tab, cur = {}, 0
            t = 0
            while cur not in tab:
                tab[cur] = t % l
                cur = M.add(cur, g)
                t += 1
            self.f[l] = tab
            self.sigma[l] = None
            for j in range(2, self.n):
                if self.K[j].p(l) != self.K[1].p(l) or self.F(l, self.mu[j][0]) != 1:
                    self.sigma[l] = j
                    break

    def F(self, l, x):
        return self.f[l][self.M.ppart(x, l)]

    # --- the current state ------------------------------------------------------------------
    def start(self, gaps):
        """rows closed up to one cycle: e_i switched at the column gaps[i]"""
        M = self.M
        self.C_ = Cover(M, self.a, self.m, self.r0)
        self.H = self.K[self.n - 1]
        self.gap = dict(gaps)
        for i in range(1, self.n):
            self.C_.switch(i, 0, gaps[i] % self.a, self.H)
        self.C_.ham(self.H)
        import numpy as np
        self.dirty = np.zeros(M.size, dtype=bool)

    def pi(self, j):
        p = self.C_.ham(self.H)
        return p if (j - 1) % 2 == 0 else self.M.mul(-1, p)

    def clean(self):
        return int((~self.dirty).sum()) // self.H.n

    def fresh(self):
        import numpy as np
        w = np.nonzero(~self.dirty)[0]
        if len(w) == 0:
            raise Bad('no clean copy')
        c = int(self.rng.choice(list(w[:200])))
        self.dirty[self.M.shift(self.H.el, c)] = True
        return c

    def geometry(self, j, near, far):
        """distances at the level j are counted from the gap of e_j"""
        self.j, self.g = j, near
        self.dir = 1 if far > near else -1
        self.omega = abs(far - near) - 1

    def col(self, x):
        return self.g + self.dir * x

    def mx(self, x):
        return self.mu[self.j][self.col(x) % self.a]

    def lam(self, y):
        return self.mu[self.j - 1][self.col(y) % self.a]

    def lin(self, *terms):
        v = 0
        for s, t in terms:
            v = self.M.add(v, self.M.mul(s, t))
        return v

    # --- operations: ('M',x) gap move, ('P',x) pair, ('R',x) ring --------------------------------
    def effect(self, op):
        t, x = op
        if t == 'M':
            return self.lin((1, self.mx(0)), (-1, self.mx(x)))
        if t == 'P':
            return self.lin((-1, self.mx(x)), (1, self.lam(x - 1)))
        raise ValueError

    def do(self, c, ops):
        """P's from the far end inwards, then M"""
        for t, x in sorted(ops, key=lambda o: (o[0] == 'M', -o[1])):
            if x > self.limit:
                raise Bad('depth %d > %d' % (x, self.limit))
            self.depth = max(self.depth, x)
            if t == 'P':
                self.C_.switch(self.j, c, self.col(x) % self.a, self.H)
                self.C_.switch(self.j - 1, c, self.col(x - 1) % self.a, self.H)
            elif t == 'M':
                self.C_.switch(self.j, c, self.col(0) % self.a, self.H, back=True)
                self.C_.switch(self.j, c, self.col(x) % self.a, self.H)

    def gen(self, H, Hp, els):
        return Hp.plus(els).n == H.n

    def lift(self, Hp):
        self.H = Hp
        self.C_.ham(Hp)

    def sub(self, R):
        """K_{j-1} + residues R[p] (None: full)"""
        M, j = self.M, self.j
        g = []
        for p in self.P:
            if R.get(p) is None:
                g += [M.ppart(b, p) for b in self.gens(self.K[j])]
            else:
                g += [M.ppart(self.mx(x), p) for x in R[p]]
        return self.K[j - 1].plus(g)

    def ell(self, H, K, y):
        return H.n // K.plus([y]).n

    def ring_ok(self, H, pi, parity=True):
        """R(2) and the step to K_{j-1}: generation, and the wanted parity at the prime 2"""
        M, j = self.M, self.j
        K = self.K[j - 1]
        al = self.mx(1)
        be = self.lin((1, pi), (-1, self.mx(1)), (-1, self.mx(2)))
        if not self.gen(H, K, [al, be]):
            return False
        if parity and 2 in self.C and (self.sigma[2] is None or j <= self.sigma[2]):
            nu = H.n // K.n
            J = self.ell(H, K, al) + self.ell(H, K, be) - 1
            return self.F(2, self.lin((nu, al), (nu, be), (J, self.lam(1)))) == 1
        return True

    def ring(self, c, extra=()):
        """R(2) in the copy c, lift to K_{j-1}, joins by squares of e_{j-1} at the distance 1"""
        self.do(c, extra)
        if 2 > self.limit:
            raise Bad('no room for the ring')
        M, j = self.M, self.j
        self.C_.switch(j, c, self.col(2) % self.a, self.H)
        K = self.K[j - 1]
        J = self.C_.join(K, [(j - 1, int(e), self.col(1) % self.a) for e in M.shift(self.H.el, c)])
        self.H = K
        self.C_.ham(K)
        self.log['ring'] += 1
        return J

    # --- the level j < j1 -------------------------------------------------------------------------
    def dry(self, pi, k):
        """the forced way for the rank k >= 3, computed in L; True if every step is possible"""
        j = self.j
        H = self.sub({})
        for r in range(k, 2, -1):
            if r < k:
                pi = self.lin((1, pi), (1, self.effect(('P', r))))
            R = {p: (list(range(1, min(self.kpj[j, p], r - 1) + 1)) if self.kpj[j, p] >= r else None) for p in self.P}
            Hp = self.sub(R)
            if not self.gen(H, Hp, [pi]):
                return False
            pi = self.M.mul(H.n // Hp.n, pi)
            H = Hp
        return self.ring_ok(H, pi, parity=False)

    def parity_after(self, pi, m, k):
        """is f_2 = 1 after the step, if m pairs in all are made?  (Lemma 3.6)"""
        j = self.j
        if 2 not in self.C or self.sigma[2] is None or j != self.sigma[2]:
            return True
        if self.K[j].p(2) == self.K[1].p(2):
            return (self.F(2, pi) + m) % 2 == 0
        if self.rank(self.K[j], self.K[0], 2) == 1:
            return True
        # D_2 on (K_j/K_{j-1})_2
        Dz = self.K[j - 1].plus([self.M.mul(2, b) for b in self.gens(self.K[j])] + [self.M.ppart(b, p) for p in self.P if p != 2 for b in self.gens(self.K[j])])
        D = 0 if pi in Dz else 1
        return (D + m) % 2 == 1

    def level(self, j, near, far, pairF=None):
        self.geometry(j, near, far)
        self.limit = self.omega
        A = [p for p in self.P if self.kpj[j, p] >= 2]
        k = max(self.kpj[j, p] for p in self.P)
        cl = self.clean()
        rich = cl >= 4
        self.log['level %s k=%d |A|=%d' % ('rich' if rich else 'poor', k, len(A))] += 1
        pi0 = self.pi(j)
        # the pair F (Section 5.4 (F)): in a copy of its own, or in the first copy that is used here
        fc = []
        if pairF:
            effF = self.effF(pairF)
            if cl >= 3:
                c = self.fresh()
                self.doF(c, pairF)
                pi0 = self.pi(j)
                self.log['F own'] += 1
                rich = cl - 1 >= 4 or (cl - 1 == 3 and len(A) <= 1)
            else:
                fc = [pairF]
                pi0 = self.lin((1, pi0), (1, effF))
                self.log['F shared'] += 1
        eff = lambda ops: self.lin((1, pi0), *[(1, self.effect(o)) for o in ops])
        if k <= 2:
            full = self.K[j]
            if k <= 1:
                plans = [[[], True], [[('P', 4)], True]]
            elif not rich:
                plans = [[[], True], [[('P', 4)], True], [[('P', 5)], True], [[('P', 6)], True], [[('P', 4), ('P', 6)], True]]
            else:
                plans = [[[], True]] + [[[('M', x)], False] for x in (1, 2, 3)] + [[[('P', x)], False] for x in (2, 3)]
            for ops, same in plans:
                if self.ring_ok(full, eff(ops)):
                    break
            else:
                raise Bad('no plan at level %d, k=%d' % (j, k))
            if not same:
                self.do(self.fresh(), ops)
                ops = []
            c = self.fresh()
            self.do(c, ops)
            for F in fc:
                self.doF(c, F)
            self.ring(c)
            self.log['plan k<=2 %s' % (ops,)] += 1
        else:
            plans = []
            if rich:
                for ka in range(0, 4 if len(A) == 2 else 2):
                    plans.append([[('M', 1)]] * ka)
                    if len(A) == 1:
                        plans.append([[('M', 1)]] * ka + [[('P', 2)]])
            else:
                plans = [[[]], [[('M', 1)]]]
                if len(A) == 1:
                    plans += [[[('P', 2)]], [[('P', k)]]]
                else:
                    p1 = max(A, key=lambda p: self.ap[p])
                    p2 = [p for p in A if p != p1][0]
                    for i in range(1, self.kpj[j, p2]):
                        y = 1 + i * self.ap[p1]
                        plans += [[[('P', y)]], [[('M', 1), ('P', y)]]]
            for pl in plans:
                flat = [o for c in pl for o in c]
                m = sum(o[0] == 'P' for o in flat) + (k - 3)
                if self.parity_after(pi0, m, k) and self.dry(eff(flat), k):
                    break
            else:
                raise Bad('no plan at level %d, k=%d' % (j, k))
            self.log['plan k>=3 %s' % ([[o[0] for o in c] for c in pl],)] += 1
            done = False
            for ops in pl:
                if ops or fc:
                    c = self.fresh()
                    self.do(c, ops)
                    for F in fc:
                        self.doF(c, F)
                    fc = []
            for r in range(k, 2, -1):
                if r < k:
                    self.do(self.fresh(), [('P', r)])
                R = {p: (list(range(1, r)) if self.kpj[j, p] >= r else None) for p in self.P}
                self.lift(self.sub(R))
            self.ring(self.fresh())
        got = self.clean()
        need = 4 if (A or cl >= 4) else 2
        if got < need:
            raise Bad('only %d clean copies left, wanted %d' % (got, need))

    # pair F = (s, x, y, near gap): E^s at x, E^{s-1} at y counted from the gap of e_s
    def effF(self, F):
        s, x, y, g, dr = F
        a = self.a
        e = self.lin((-1, self.mu[s][(g + dr * x) % a]), (1, self.mu[s - 1][(g + dr * y) % a]))
        return e if (s - self.j) % 2 == 0 else self.M.mul(-1, e)

    def doF(self, c, F):
        s, x, y, g, dr = F
        self.C_.switch(s, c, (g + dr * x) % self.a, self.H)
        self.C_.switch(s - 1, c, (g + dr * y) % self.a, self.H)

    # --- the first step, in X ------------------------------------------------------------------------
    def first(self, j):
        """level j = j1.  Returns the near gap d and the far gap for the lower levels."""
        a, M = self.a, self.M
        kk = {p: self.kpj[j, p] for p in self.P}
        A = [p for p in self.P if kk[p] >= 2]
        k = max(kk.values())
        s2 = self.sigma.get(2)
        self.log['first k=%d |A|=%d' % (k, len(A))] += 1

        def base(d, far=None, upper=None):
            far = a - 1 if far is None else far
            g = {}
            for i in range(1, self.n):
                if (i - j) % 2 == 0:
                    g[i] = 0 if i >= j else d
                else:
                    g[i] = far if i < j else a - 1
            if upper:
                g.update(upper)
            self.start(g)
            self.geometry(j, 0, far)
            self.limit = self.omega
            self.dfar = far
            return self.pi(j)

        full = self.K[j]
        # is f_2 wrong although no level j <= j1 can repair it?
        wrong = False
        if 2 in self.C and s2 is not None and s2 > j:
            pi = base(2)
            wrong = self.F(2, pi) == 0
        pre = None
        far = a - 1
        if wrong:
            self.log['sigma>j1 wrong, distance %d' % min(3, s2 - j)] += 1
            if s2 >= j + 3:
                # any place on rows above b_{j1}: E^s at the distance 2, E^{s-1} at 1 from the gap of e_s
                g = 0 if (s2 - j) % 2 == 0 else a - 1
                dr = 1 if g == 0 else -1
                pre = [(s2, g + 2 * dr), (s2 - 1, g + dr)]
            elif s2 == j + 2:
                pre = [(s2, a - 2), (s2 - 1, a - 3)]
            elif k <= 2:
                far = a - 3
                pre = [(s2, a - 3), (s2 - 1, a - 2)]
            else:
                return self.first_combined(j, base, k)

        def build(d):
            pi = base(d, far)
            if pre:
                for i, x in pre:
                    self.C_.switch(i, 0, x, self.H)
                pi = self.pi(j)
                if self.F(2, pi) != 1:
                    raise Bad('repair of f_2 failed')
            return pi

        if k <= 1:
            for d, ops in ((2, []), (4, [('P', 4)])):
                pi = build(d)
                if self.ring_ok(full, self.lin((1, pi), *[(1, self.effect(o)) for o in ops])):
                    self.ring(0, ops)
                    self.log['first d=%d' % d] += 1
                    return d, far
            raise Bad('first step k<=1')

        if k == 2:
            pi = build(2)
            if self.ring_ok(full, pi):
                self.ring(0)
                self.log['first d=2'] += 1
                return 2, far
            if far == a - 3:
                # sigma(2) = j1+1: K_j/K_{j-1} is a p-group; plain lifts
                p = A[0]
                Hp = self.sub({p: [1]})
                self.lift(Hp)
                self.do(self.fresh(), [('P', 1 + self.ap[p])])
                self.lift(self.K[j - 1])
                self.log['first k=2, plain'] += 1
                return 2, far
            if A == [2]:
                pi = build(4)
                ops = [('P', 4)]
                if not self.ring_ok(full, self.lin((1, pi), (1, self.effect(ops[0])))):
                    raise Bad('first step A={2}')
                self.ring(0, ops)
                self.log['first d=4'] += 1
                return 4, far
            q = max(p for p in A if p != 2)          # an odd prime, not 3 if there is a choice
            one = {p: ([1] if p == q else None) for p in self.P}
            for d, ops in ((2, []), (4, [('P', 4)])) if q != 3 else ((2, []), (5, [('P', 5)])):
                pi = build(d)
                p1 = self.lin((1, pi), *[(1, self.effect(o)) for o in ops])
                H2 = self.sub(one)
                be = self.lin((1, p1), (-1, self.mx(1)), (-1, self.mx(2)))
                if H2.plus([be]).n == full.n:
                    break
            else:
                raise Bad('first step: E_q')
            if self.ring_ok(full, p1):
                self.ring(0, ops)
                self.log['first d=%d' % d] += 1
                return d, far
            # keep the ring, lift at q
            self.do(0, ops)
            self.C_.switch(j, 0, self.col(2), self.H)
            nu = full.n // H2.n
            lab, cyc = self.C_.labels(H2)
            if cyc != nu + 1:
                raise Bad('keep ring: %d cycles, expected %d' % (cyc, nu + 1))
            reps, seen = [], set()
            for c in full.el:
                key = int(min(M.shift(H2.el, int(c))))
                if key not in seen:
                    seen.add(key)
                    reps.append(int(c))
            for c in reps[1:]:
                self.C_.switch(j - 1, c, self.col(1), H2)
            self.H = H2
            # the ring and the joins lie at distances <= d, so the copy of the ring stays clean
            x = 1 + self.ap[q]
            while x < d + 2 or any(p != q and (x - 1) % p == 0 for p in A):
                x += self.ap[q]
            self.do(self.fresh(), [('P', x)])
            K = self.K[j - 1]
            self.C_.join(K, [(j - 1, int(e), self.col(1)) for e in H2.el])
            self.H = K
            pi = self.pi(j)
            if 2 in self.C and s2 is not None and j <= s2 and self.F(2, pi) != 1:
                raise Bad('parity after the kept ring')
            self.log['first k=2, ring kept, d=%d' % d] += 1
            return d, far

        # k >= 3
        A3 = [p for p in A if kk[p] >= 3]
        p0 = max(A3, key=lambda p: self.ap[p])
        d = 6 if (p0 == 3 and kk[3] == 3) else 4
        pi = build(d)
        R = {p: None for p in self.P}
        k0 = kk[p0]
        R[p0] = list(range(5 - k0, 4)) if k0 >= 4 else [1, 2]
        Hp = self.sub(R)
        pairs = 0
        if not self.gen(self.H, Hp, [pi]):
            self.do(0, [('P', d)])
            pairs += 1
        self.lift(Hp)
        self.dirty[:] = False
        # removal of the other residues, prime by prime
        todo = []
        if k0 >= 4:
            todo.append((p0, 3))
            todo += [(p0, r) for r in range(5 - k0, 1)]
        for p in sorted([p for p in A3 if p != p0], key=lambda p: -self.ap[p]):
            todo += [(p, r) for r in range(kk[p], 2, -1)]
        Q = 1
        done = []
        for p, r in todo:
            if p != p0 and p not in done:
                done.append(p)
            if R[p] is None:
                R[p] = list(range(1, r + 1))
            R2 = dict(R)
            R2[p] = [y for y in R[p] if y != r]
            H2 = self.sub(R2)
            if not self.gen(self.H, H2, [self.pi(j)]):
                if r == 0:
                    ops = [('M', 1)]
                elif p == p0:
                    x = r + self.ap[p0]
                    if x == 5:
                        x += self.ap[p0]
                    ops = [('P', x)]
                    pairs += 1
                else:
                    x = 1 + self.ap[p0]
                    while (x - r) % self.ap[p]:
                        x += self.ap[p0]
                    if x < d + 2:
                        raise Bad('column')
                    ops = [('P', x)]
                    pairs += 1
                self.do(self.fresh(), ops)
                self.log['first S1 %s' % ops[0][0]] += 1
            self.lift(H2)
            R = R2
            if self.clean() < 2:
                raise Bad('first: copies')
        aA3 = 1
        for p in A3:
            aA3 *= self.ap[p]
        c = self.fresh()
        ops = []
        if not self.ring_ok(self.H, self.pi(j)):
            x = 1 + aA3
            while x < d + 2 or any(p not in A3 and (x - 1) % p == 0 for p in A):
                x += aA3
            ops = [('P', x)]
            if not self.ring_ok(self.H, self.lin((1, self.pi(j)), (1, self.effect(ops[0])))):
                raise Bad('first k>=3: end')
            self.log['first S2/S3'] += 1
        self.ring(c, ops)
        self.log['first d=%d' % d] += 1
        return d, far

    def first_combined(self, j, base, k):
        """sigma(2) = j1+1, f_2 wrong, k = k_p >= 3; K_j/K_{j-1} is a p-group"""
        a = self.a
        p = [q for q in self.P if self.kpj[j, q] >= 2][0]
        if k == 3:
            r = 1
        elif k == 4:
            r = 1 if p == 3 else 0
        elif k == 5:
            r = -1
        else:
            r = -2
        far = a - 4
        res = list(range(r, r + k - 1))
        for u in (a - 2, a - 3):
            base(0, far)
            self.C_.switch(j + 1, 0, a - 4, self.H)
            self.C_.switch(j, 0, u, self.H)
            pi = self.pi(j)
            if self.F(2, pi) != 1:
                raise Bad('combined: f_2')
            Hp = self.sub({p: res})
            if self.gen(self.H, Hp, [pi]):
                break
        else:
            raise Bad('combined: no column')
        self.lift(Hp)
        self.dirty[:] = False
        ap = self.ap[p]
        while res != [1, 2]:
            if res[0] < 0:
                rem, op = res[0], ('P', ap + res[0])
            elif res[0] == 0 and len(res) == 3:
                rem, op = 0, ('M', 1)
            else:
                rem, op = res[-1], ('P', res[-1])
            new = [y for y in res if y != rem]
            H2 = self.sub({p: new})
            if not self.gen(self.H, H2, [self.pi(j)]):
                self.do(self.fresh(), [op])
            self.lift(H2)
            res = new
        if not self.ring_ok(self.H, self.pi(j)):
            raise Bad('combined: ring')
        self.ring(self.fresh())
        self.log['first combined k=%d' % k] += 1
        return 0, far

    # --- World I, L != K_1, layout A ---------------------------------------------------------------
    def descend(self):
        """from L to K_1; returns near and far gap of e_1"""
        real = [j for j in range(2, self.n) if self.K[j].n != self.K[j - 1].n]
        j1 = max(real)
        self.depth = 0
        d, far = self.first(j1)
        self.d = d
        if self.clean() < (4 if any(self.kpj[j1, p] >= 2 for p in self.P) else 2):
            raise Bad('first step: %d clean copies' % self.clean())
        gapof = lambda i: d if (i - j1) % 2 == 0 else far
        s2 = self.sigma.get(2)
        waiting = None
        for j in range(j1 - 1, 0, -1):
            if 2 in self.C and s2 == j and j > 1 and self.K[j].n == self.K[j - 1].n:
                # the parity can only be repaired by the pair F
                self.geometry(j, gapof(j), gapof(j - 1))
                if self.F(2, self.pi(1)) == 0:
                    waiting = j
            if j == 1:
                break
            if self.K[j].n == self.K[j - 1].n:
                continue
            F = None
            if waiting:
                F = self.placeF(waiting, j, gapof)
                waiting = None
            self.level(j, gapof(j), gapof(j - 1), F)
            if 2 in self.C and (s2 is None or j <= s2) and self.F(2, self.pi(1)) != 1:
                if not (s2 == j - 1 and self.K[j - 1].n == self.K[j - 2].n) and not (s2 is not None and s2 < j):
                    raise Bad('f_2 lost at level %d' % j)
        self.geometry(1, gapof(1), gapof(2))
        if waiting:
            F = self.placeF(waiting, 1, gapof)
            c = self.fresh()
            self.doF(c, F)
            self.usable = True          # this copy is still good at the distances 1..omega-2
            self.dirty[self.M.shift(self.H.el, c)] = False
            self.log['F at level 1'] += 1
        if 2 in self.C and self.F(2, self.pi(1)) != 1:
            raise Bad('f_2 = 0 at K_1')

    def placeF(self, s, j, gapof):
        """the far end of the window, seen from the gap of e_j"""
        g, h = gapof(s), gapof(s - 1)
        dr = 1 if h > g else -1
        om = abs(h - g) - 1
        if (s - j) % 2:                      # the gap of e_s is the far one
            return (s, 2, 1, g, dr)
        return (s, om, om - 1, g, dr)

    # --- at K_1 ----------------------------------------------------------------------------------------
    def sub1(self, R):
        M = self.M
        g = []
        for p in self.P:
            if R.get(p) is None:
                g += [M.ppart(b, p) for b in self.gens(self.K[1])]
            else:
                g += [M.ppart(self.mx(x), p) for x in R[p]]
        return M.span(g)

    def kprime(self):
        return self.sub1({p: [1, 2] for p in self.N})

    def end_ok(self, H, pi, q):
        """hypotheses of the end lemma for the product pi in H = K_1'"""
        V = self.sub1({p: [2] for p in self.N})
        for p in self.N:
            Vp = H.plus([]) if False else self.M.span([self.M.ppart(self.mx(2), p)] + [self.M.mul(p, self.M.ppart(b, p)) for b in self.gens(H)])
            pp = self.M.ppart(pi, p)
            bad = [1] if q == 1 or len(self.N) > 1 or p == 2 else [1, 2]
            for b in bad:
                if self.lin((1, pp), (-b, self.M.ppart(self.mx(1), p))) in Vp:
                    return False
        return True

    def dry1(self, pi, k, q):
        H = self.K[1]
        for r in range(k, 2, -1):
            if r < k:
                pi = self.lin((1, pi), (1, self.effect(('M', r - 1 if r >= 4 else 1))))
            R = {p: ((list(range(r - 1)) if r >= 4 else [1, 2]) if self.kpj[1, p] >= r else None) for p in self.P}
            Hp = self.sub1(R)
            if not self.gen(H, Hp, [pi]):
                return False
            pi = self.M.mul(H.n // Hp.n, pi)
            H = Hp
        return self.end_ok(H, pi, q)

    def q(self):
        co = [l for l in self.C if l != 2]
        return 1 if not co else (3 if self.N == [2] else 2)

    def level1(self):
        """from K_1 to K_1' in different copies"""
        q = self.q()
        self.limit = self.omega
        k = max(self.kpj[1, p] for p in self.N)
        cl = self.clean()
        pi = self.pi(1)
        plans = [[]]
        if len(self.N) == 1:
            plans += [[('M', x)] for x in ((1, 2) if k == 2 else (1,) if k == 3 else (k - 1,))]
        elif cl >= 4:
            ks = sorted(self.kpj[1, p] for p in self.N)
            if ks[0] == k or k == 3:
                x0 = k - 1 if k >= 4 else 1
                plans += [[('M', x0)] * t for t in (1, 2, 3)] if k >= 3 else [[('M', x)] for x in (1, 2, 3)]
            else:
                plans += [[('M', x)] for x in range(1, k - 1)] + [[('M', k - 1)]] + [[('M', k - 1), ('M', x)] for x in range(1, k - 1)]
        else:
            plans += [[('M', x)] for x in range(1, self.a - 3)]
        for ops in plans:
            if self.dry1(self.lin((1, pi), *[(1, self.effect(o)) for o in ops]), k, q):
                break
        else:
            raise Bad('level 1: no plan, k=%d' % k)
        self.log['level1 k=%d plan %d' % (k, len(ops))] += 1
        for o in ops:
            self.do(self.fresh(), [o])
        for r in range(k, 2, -1):
            if r < k:
                self.do(self.fresh(), [('M', r - 1 if r >= 4 else 1)])
            R = {p: ((list(range(r - 1)) if r >= 4 else [1, 2]) if self.kpj[1, p] >= r else None) for p in self.P}
            self.lift(self.sub1(R))
        if self.clean() < q:
            raise Bad('%d sites, wanted %d' % (self.clean(), q))
        import numpy as np
        sites = []
        while len(sites) < q:
            sites.append((self.fresh(), 0))
        self.end(sites)

    def end(self, sites):
        """the end lemma; sites = (copy, column offset of the gap)"""
        M, C = self.M, self.C_
        H = self.H
        V = self.sub1({p: [2] for p in self.N})
        c0, o0 = sites[0]
        C.switch(1, c0, self.col(o0 + 2) % self.a, H)
        used = C.join(V, [(1, int(c), self.col(o0 + 2) % self.a) for c in M.shift(H.el, c0)], back=True)
        if used != 1:
            raise Bad('end lemma: %d joins' % used)
        self.H = V
        C.ham(V)
        co = [l for l in self.C if l != 2]
        if self.good_end():
            self.log['end i=0'] += 1
            return
        if not co:
            raise Bad('end: product')
        # one pair of interlaced squares of the reserve
        res = [(int(c), o) for (cc, o) in sites[1:] for c in self.reps(M.shift(H.el, cc), V)]
        import copy
        for u in range(len(res)):
            for w in range(u + 1, len(res)):
                s, l = C.s.copy(), C.l.copy()
                for (c, o) in (res[u], res[w]):
                    C.switch(1, c, self.col(o + 2) % self.a, V)
                try:
                    C.ham(V)
                    if self.good_end():
                        self.log['end i=1'] += 1
                        return
                    raise RuntimeError
                except Bad:
                    C.s, C.l = s, l
                except RuntimeError:
                    raise Bad('end: interlaced pair, wrong product')
        raise Bad('end: no interlaced pair in the reserve of %d squares' % len(res))

    def reps(self, els, V):
        out, seen = [], set()
        for c in els:
            key = int(min(self.M.shift(V.el, int(c))))
            if key not in seen:
                seen.add(key)
                out.append(int(c))
        return out

    def good_end(self):
        pr = self.C_.ham(self.H)
        one = self.M.span([])
        if one.plus([pr]).n != self.H.n:
            return False
        n = self.C_.walk((0, 0, self.free0()), one)[0]
        if n != self.M.size * self.a * self.n:
            raise Bad('not a Hamiltonian cycle of the cover')
        return True

    def free0(self):
        for x in range(self.a):
            if self.C_.s[0, x, 0]:
                return x

    # --- all A_j empty and an odd prime in C: protected sites, layouts B and C -----------------------------
    def protected(self):
        a = self.a
        real = [j for j in range(2, self.n) if self.K[j].n != self.K[j - 1].n]
        j1 = max(real)
        Lam = self.K[self.n - 1].n // self.K[1].n
        self.depth = 0
        two = self.N == [2] and Lam <= 3
        if not two:
            dR = 2 if j1 % 2 == 0 else 3
            g = {1: 0}
            for i in range(2, self.n):
                if i < j1:
                    g[i] = a - 1 - dR if i % 2 == 0 else 3
                elif i == j1:
                    g[i] = a - 1
                else:
                    g[i] = 3 if (i - j1) % 2 else a - 1
            self.start(g)
            self.geometry(j1, a - 1, 0)
            self.limit = 2
            self.ring(0)
            for j in range(j1 - 1, 1, -1):
                if self.K[j].n == self.K[j - 1].n:
                    continue
                self.geometry(j, g[j], 3 if j % 2 == 0 else a - 1 - dR)
                if j == 2:
                    self.geometry(j, g[j], 2)
                self.limit = self.omega
                self.ring(self.fresh())
            offs = [0]
            self.log['layout B'] += 1
        else:
            st = max(4, self.ap[2])
            g = {1: 0, 2: a - 1}
            for i in range(3, self.n):
                g[i] = 0 if i % 2 else 1
            if j1 == 3:
                g[3] = a - 4
            elif j1 >= 4:
                g[j1] = 4
            self.start(g)
            self.C_.switch(1, 0, st, self.H)
            self.C_.switch(2, 0, st - 1, self.H)
            if j1 == 2:
                self.geometry(2, a - 1, 0)
            else:
                self.geometry(j1, g[j1], a)
            self.limit = 2
            self.ring(0)
            offs = [0, st]
            self.log['layout C'] += 1
        # level 1
        self.geometry(1, 0, a - 1 - (3 if two or j1 % 2 else 2) if j1 > 2 or two else a - 3)
        q, k = self.q(), self.kpj[1, self.N[0]]
        self.limit = self.a
        pi = self.pi(1)
        plans = [[]] + [[('M', x)] for x in ((1, 2) if k == 2 else (1,) if k == 3 else (k - 1,))]
        for ops in plans:
            if self.dry1(self.lin((1, pi), *[(1, self.effect(o)) for o in ops]), k, q):
                break
        else:
            raise Bad('protected: level 1')
        moved = []

        def gapmove(x):
            # second site of a copy that was not used yet (clean copy if there is one site per copy)
            c = self.fresh()
            o = offs[-1]
            self.C_.switch(1, c, o, self.H, back=True)
            self.C_.switch(1, c, o + x, self.H)
            moved.append((c, o, self.H))
        for _, x in ops:
            gapmove(x)
        for r in range(k, 2, -1):
            if r < k:
                gapmove(r - 1 if r >= 4 else 1)
            R = {p: ((list(range(r - 1)) if r >= 4 else [1, 2]) if self.kpj[1, p] >= r else None) for p in self.P}
            self.lift(self.sub1(R))
        bad = set()
        for c, o, H in moved:
            for e in self.M.shift(H.el, c):
                bad.add((int(e), o))
        sites = [(c, o) for o in offs for c in self.reps(range(self.M.size), self.H) if (c, o) not in bad]
        if len(sites) < q:
            raise Bad('protected: %d sites' % len(sites))
        self.rng.shuffle(sites)
        self.end(sites[:q])

    # --- L = K_1 -----------------------------------------------------------------------------------------------
    def allone(self):
        a, q = self.a, self.q()
        k = max(self.kpj[1, p] for p in self.N)
        aN = 1
        for p in self.N:
            aN *= self.ap[p]
        st = aN if aN >= 4 else 2 * aN if aN >= 2 and 2 * aN >= 4 else 4
        self.depth = 0
        s2 = self.sigma.get(2)
        for beta in (0, 2):
            g = {i: 0 if i % 2 else a - 1 for i in range(1, self.n)}
            extra = []
            if beta:
                r, o = (s2, s2 - 1) if s2 % 2 == 0 else (s2 - 1, s2)
                for i in range(2, r, 2):
                    g[i] = a - 3
                extra = [(r, a - 3), (o, a - 2)]
            self.start(g)
            for i, x in extra:
                self.C_.switch(i, 0, x, self.H)
            self.C_.ham(self.H)
            for t in range(1, q):
                self.C_.switch(1, 0, t * st, self.H)
                self.C_.switch(2, 0, t * st - 1, self.H)
            self.geometry(1, 0, a - 1)
            pi = self.pi(1)
            u = (q - 1) * st + 3 if q > 1 else max(k - 1, 3)
            ok = None
            for x in range(u + 1, a - 1 - beta):
                p1 = self.lin((1, pi), (-1, self.mu[1][x]), (1, self.mu[2][u]))
                if 2 in self.C and self.F(2, p1) != 1:
                    continue
                if self.dry1(p1, k, q):
                    ok = x
                    break
            if ok is not None:
                break
            if not (2 in self.C and s2 is not None):
                raise Bad('L=K1: no column')
        else:
            raise Bad('L=K1: no column, beta')
        self.log['L=K1 k=%d beta=%d q=%d' % (k, beta, q)] += 1
        self.C_.switch(2, 0, u, self.H)
        self.C_.switch(1, 0, ok, self.H)
        self.C_.ham(self.H)
        offs = [t * st for t in range(q)]
        moved = []
        for r in range(k, 2, -1):
            if r < k:
                x = r - 1 if r >= 4 else 1
                c = self.fresh()
                self.C_.switch(1, c, 0, self.H, back=True)
                self.C_.switch(1, c, x, self.H)
                moved.append((c, 0, self.H))
            R = {p: ((list(range(r - 1)) if r >= 4 else [1, 2]) if self.kpj[1, p] >= r else None) for p in self.P}
            self.lift(self.sub1(R))
        bad = {(int(e), o) for c, o, H in moved for e in self.M.shift(H.el, c)}
        sites = [(c, o) for o in offs for c in self.reps(range(self.M.size), self.H) if (c, o) not in bad]
        if len(sites) < q:
            raise Bad('L=K1: sites')
        self.end(sites[:q])

    def world1(self):
        L = self.K[self.n - 1]
        if L.n == self.K[1].n:
            self.allone()
            return
        someA = any(self.kpj[j, p] >= 2 for j in range(2, self.n) for p in self.P)
        if [l for l in self.C if l != 2] and not someA:
            self.protected()
            return
        self.descend()
        if not self.N:      # K_1 = 0: only the levels are tested
            self.C_.ham(self.H)
            if self.H.n != self.K[1].n or not self.good_end():
                raise Bad('end')
            return
        self.level1()


class RunII(Run):
    """World II, P = {2, q} (Proposition 4.2) and P = {p} (Proposition 4.1, case (1))"""

    def pairs2(self, c, ops, rings):
        """level 2: pairs ops (list of x) and rings at the distances in `rings`, in one copy"""
        self.do(c, [('P', x) for x in ops])
        for x in rings:
            self.C_.switch(2, c, self.col(x) % self.a, self.H)

    def world2(self):
        M, n = self.M, self.n
        K = self.K
        L = K[n - 1]
        self.depth = 0
        q = [p for p in self.P if p != 2][0] if self.P != [2] else 2
        const = lambda l: l in self.C and self.sigma[l] is None
        if all(const(p) for p in self.P):
            if n % 2:
                return False
            self.start({i: 0 if i % 2 else self.a - 1 for i in range(1, n)})
            self.H = L
            if not self.good_end():
                raise Bad('(a)')
            self.log['II (a)'] += 1
            return True
        if len(self.P) == 1:
            goal = self.P[0]
            if self.sigma.get(goal) != 2:
                return False
        elif self.sigma.get(q) == 2:
            goal = q
        elif const(q) and self.sigma.get(2) == 2:
            goal = 2
        else:
            return False
        s2 = self.sigma.get(2) if len(self.P) == 2 else 2
        if len(self.P) == 2 and 2 not in self.P:
            return False                       # two odd primes: Propositions 4.3 and 4.4
        real = [j for j in range(2, n) if K[j].n != K[j - 1].n]
        j1 = max(real) if real else 1
        inX = j1 <= 2
        if goal == 2 and len(self.P) == 2:          # case (c)
            g = {i: (0 if (i - max(j1, 2)) % 2 == 0 and i >= max(j1, 2) else 2 if (i - max(j1, 2)) % 2 == 0 else self.a - 1) for i in range(1, n)}
            self.start(g)
            for j in range(j1, 2, -1):
                if K[j].n == K[j - 1].n:
                    continue
                near = g[j]
                self.geometry(j, near, self.a - 1 if near != self.a - 1 else (2 if j < j1 else 0))
                self.limit = self.omega
                c = 0 if j == j1 else self.fresh()
                if not self.gen(self.H, K[j - 1], [self.pi(j)]):
                    self.do(c, [('P', 2)])
                self.lift(K[j - 1])
                if j == j1:
                    self.dirty[:] = False
            self.geometry(2, g[2], self.a - 1 if g[2] != self.a - 1 else (2 if j1 > 2 else 0))
            self.limit = self.omega
            if K[2].n == K[1].n:
                if self.F(2, self.pi(1)) == 0:
                    self.do(0 if inX else self.fresh(), [('P', 2)])
                self.log['II (c) K2=K1'] += 1
            else:
                Dz = K[1].plus([M.mul(2, b) for b in self.gens(K[2])])
                D = 0 if self.pi(2) in Dz else 1
                m = (D + 1) % 2
                fq = self.F(q, self.pi(2)) if K[2].p(q) == K[1].p(q) else None
                nu = K[2].n // K[1].n
                r = 1 if (nu * (fq * (1) - 1) + 1) % q else 3
                # normalisation: f_q of the product counted with eps(b_1) = -1
                r = None
                for rr in (1, 3):
                    pi1 = self.pi(1)
                    if (nu * (self.F(q, pi1) + rr) - rr) % q:
                        r = rr
                        break
                if r is None:
                    raise Bad('(c): no r')
                if inX:
                    self.pairs2(0, [8] if m else [], [2, 4, 6][:r])
                else:
                    c1, c2 = self.fresh(), self.fresh()
                    if r == 1:
                        self.pairs2(c2, [4] if m else [], [2])
                    else:
                        self.pairs2(c1, [], [2, 4])
                        self.pairs2(c2, [4] if m else [], [2])
                cand = [(1, int(e), self.col(x) % self.a) for c in (([0] if inX else [c1, c2])) for x in (1, 3, 5)[:r] for e in M.shift(K[2].el, c)
                        ] if True else []
                cand = [(i, e, x) for (i, e, x) in cand if self.C_.s[0, x, e]]
                J = self.C_.join(K[1], cand)
                if J != r:
                    raise Bad('(c): J=%d r=%d' % (J, r))
                self.H = K[1]
                self.log['II (c) rings %d' % r] += 1
            if not self.good_end():
                raise Bad('(c): end')
            return True
        # case (b), and one prime
        waiting = None
        if j1 >= 3:
            sv = self.C
            if len(self.P) == 1:
                self.C = []
            d, far = self.first(j1)
            gapof = lambda i: d if (i - j1) % 2 == 0 else far
            for j in range(j1 - 1, 2, -1):
                if 2 in self.C and s2 == j and K[j].n == K[j - 1].n and self.F(2, self.pi(1)) == 0:
                    waiting = j
                if K[j].n == K[j - 1].n:
                    continue
                F = self.placeF(waiting, j, gapof) if waiting else None
                self.level(j, gapof(j), gapof(j - 1), F)
                waiting = None
            self.C = sv
            self.geometry(2, gapof(2), gapof(1))
        else:
            g = {i: 0 if i % 2 == 0 else self.a - 1 for i in range(1, n)}
            self.start(g)
            if len(self.P) == 2 and 2 in self.C and s2 is not None and s2 >= 3 and self.F(2, self.pi(1)) == 0:
                if s2 % 2:
                    e = [(s2, self.a - 3), (s2 - 1, self.a - 2)]
                else:
                    e = [(s2, self.a - 2), (s2 - 1, self.a - 3)]
                for i, x in e:
                    self.C_.switch(i, 0, x, self.H)
                self.log['II (b) L=K2, sigma(2)>=3'] += 1
            self.geometry(2, 0, self.a - 1)
        self.limit = self.omega
        if waiting:
            c = self.fresh()
            self.doF(c, self.placeF(waiting, 2, gapof))
            self.log['II (b) F before level 2'] += 1
        ring = self.rank(K[2], K[0], goal) > 1 or (len(self.P) == 2 and 2 in self.C and self.rank(K[2], K[0], 2) > 1)
        for m in range(4):
            if ring:
                if inX:
                    plan = [([4, 6, 8][:m], [2])]
                else:
                    plan = [([4][:m], [2]), ([2, 4][:max(0, m - 1)], [])]
            else:
                plan = [([2, 4, 6][:m], [])] if inX else [([2, 4][:m], []), ([2][:max(0, m - 2)], [])]
            pi = self.pi(2)
            for ops, _ in plan:
                pi = self.lin((1, pi), *[(1, self.effect(('P', x))) for x in ops])
            full = self.H
            if ring:
                al, be = self.mx(1), self.lin((1, pi), (-1, self.mx(1)), (-1, self.mx(2)))
                if not self.gen(full, K[1], [be]) and self.rank(K[2], K[1], 2) and 2 in self.P and False:
                    continue
                nu = full.n // K[1].n
                J = self.ell(full, K[1], al) + self.ell(full, K[1], be) - 1
                res = self.lin((nu, al), (nu, be), (J, self.lam(1)))
            else:
                if not self.gen(full, K[1], [pi]):
                    continue
                res = M.mul(full.n // K[1].n, pi)
            if M.span([res]).n == K[1].n:
                break
        else:
            raise Bad('(b): no m')
        self.log['II (b) ring=%s m=%d X=%s' % (ring, m, inX)] += 1
        c1 = 0 if inX else self.fresh()
        for i, (ops, rg) in enumerate(plan):
            if i and not ops:
                continue
            self.pairs2(c1 if i == 0 else self.fresh(), ops, rg)
        if ring:
            self.C_.join(K[1], [(1, int(e), self.col(1) % self.a) for e in M.shift(self.H.el, c1)])
        self.H = K[1]
        self.C_.ham(self.H)
        if not self.good_end():
            raise Bad('(b): end')
        return True


def parity_case(rng):
    """P = {2,p}, all (K_e)_2 cyclic; the 2-parts are arranged to hit all positions of sigma(2)"""
    a = rng.choice([10, 10, 10, 14, 14, 20, 30, 22])
    p = rng.choice([p for p in (3, 5, 7, 11) if a % p == 0])
    n = rng.choice([4, 6, 6, 8])
    parts, size = [], 1
    for _ in range(rng.choice([1, 2, 2, 3])):
        k = rng.randint(1, min(ppart_of(a, p), 5))
        if size * p ** k * 2 * n * a <= LIMIT:
            parts.append(('F', p, k))
            size *= p ** k
    kind = rng.choice([1, 1, 2, 2, 4])
    two = [('Z', 2, 1, 1)] if kind == 1 else [('Z', 2, 2, rng.choice([1, 3]))] if kind == 2 else [('Z', 2, 1, 1), ('Z', 2, 1, 1)]
    M = Module(two + parts)
    if M.size * n * a > LIMIT:
        return None
    dead = rng.randint(2, n)        # first edge with another 2-part
    m = []
    zero = rng.choice([0.2, 0.5, 0.8])
    base = [1] * len(two) if len(two) == 1 else [1, 0]
    for i in range(1, n):
        v = [0] * M.d
        if i < dead:
            v[:len(two)] = base
        elif i == dead:
            v[:len(two)] = rng.choice([[0], [2]] if kind == 2 else [[0]]) if len(two) == 1 else rng.choice([[0, 1], [1, 1], [0, 0]])
        else:
            v[:len(two)] = [rng.randrange(4)] if kind == 2 else [rng.randrange(2) for _ in two]
        w = M.idx(v)
        if i == 1 or rng.random() > zero:
            w = M.add(w, M.ppart(rng.randrange(M.size), p))
        m.append(w)
    fixed = [c for c in range(M.size) if M.sig(c) == c]
    return M, a, m, rng.choice(fixed)


def combined_case(rng):
    """P = {2,p}, sigma(2) = j1+1 and rank >= 3 at the level j1 (Section 5.4 (G), last part); K_1 = 0 at p or not"""
    a, p = rng.choice([(10, 5), (10, 5), (14, 7), (30, 3), (30, 5), (90, 3)])
    n = rng.choice([4, 6])
    k = rng.randint(3, min(ppart_of(a, p), 5))
    j1 = rng.randint(2, n - 2)
    M = Module([('Z', 2, 1, 1), ('F', p, k)] + ([('F', p, 2)] if p ** (k + 2) * 2 * n * a <= LIMIT else []))
    if M.size * n * a > LIMIT:
        return None
    m = []
    for i in range(1, n):
        v = [1 if i <= j1 else 0 if i == j1 + 1 else rng.randrange(2)] + [0] * (M.d - 1)
        if i == j1:
            v[1:1 + k] = [rng.randint(1, p - 1)] + [rng.randrange(p) for _ in range(k - 1)]
        if i == 1 and M.d > 1 + k:
            v[1 + k:] = [rng.randint(1, p - 1), rng.randrange(p)]
        if i > j1:
            v[1:] = [rng.randrange(p) for _ in range(M.d - 1)]
        m.append(M.idx(v))
    fixed = [c for c in range(M.size) if M.sig(c) == c]
    return M, a, m, rng.choice(fixed)


def twochange_case(rng):
    """World II, P = {2,q}, q constant, a change at 2 between e_1 and e_2 (Proposition 4.2 (c))"""
    a, q = rng.choice([(10, 5), (14, 7), (20, 5), (30, 3), (30, 5)])
    n = rng.choice([4, 6, 8])
    r2 = rng.choice([2, 2, 3])
    M = Module([('Z', q, 1, 1)] + [('Z', 2, 1, 1)] * r2)
    if M.size * n * a > LIMIT:
        return None
    m = []
    for i in range(1, n):
        two = [0] * r2
        if i == 1:
            two[0] = 1
        elif i == 2:
            two = rng.choice([[0] * r2, [0, 1] + [0] * (r2 - 2), [1, 1] + [0] * (r2 - 2)])
        else:
            two = [rng.randrange(2) for _ in range(r2)]
        m.append(M.idx([1] + two))
    fixed = list(range(M.size))
    return M, a, m, rng.choice(fixed)


# --- random data ------------------------------------------------------------------------------------------
def random_case(rng):
    a = rng.choice([10, 10, 10, 14, 15, 15, 20, 20, 21, 22, 30, 30, 40, 45])
    pr = [p for p in (2, 3, 5, 7, 11) if a % p == 0]
    P = rng.sample(pr, min(len(pr), rng.choice([1, 2, 2, 2])))
    n = rng.choice([4, 4, 6]) if 2 in P else rng.choice([4, 5, 6])
    parts = []
    size = 1
    want = rng.choice([1, 2, 3, 4])
    for p in P:
        ap = ppart_of(a, p)
        for _ in range(rng.choice([1, 1, 2, 3]) if want > 1 else 1):
            if rng.random() < 0.25:
                e = rng.choice([1, 2])
                u = 1
                if e == 2 and ap >= p:
                    u = rng.choice([1, 1 + p])
                q = ('Z', p, e, u)
                s = p ** e
            else:
                k = rng.randint(1, ap)
                q = ('F', p, k)
                s = p ** k
            if size * s * n * a > LIMIT:
                continue
            size *= s
            parts.append(q)
    if not parts:
        return None
    M = Module(parts)
    m = []
    for i in range(n - 1):
        v = 0
        for p in M.primes:
            if rng.random() < 0.75:
                w = M.ppart(rng.randrange(M.size), p)
                if rng.random() < 0.3:
                    w = M.mul(p, w)
                if rng.random() < 0.3:      # push into the image of sigma - 1
                    w = M.add(M.sig(w), M.mul(-1, w))
                v = M.add(v, w)
        m.append(v)
    if rng.random() < 0.15:
        m[0] = 0
        if n > 4 and rng.random() < 0.5:
            m[1] = 0
    fixed = [c for c in range(M.size) if M.sig(c) == c]
    return M, a, m, rng.choice(fixed)


def admissible(R):
    """the hypotheses that come from the group and from the choice of e_1"""
    if R.K[R.n - 1].n != R.M.size:
        return False
    if not R.N and (R.C or R.K[1].n > 1) and not any(R.kpj[j, p] >= 3 for j in range(2, R.n) for p in R.P if R.C == [2]):
        return False                       # World II, or e_1 badly chosen
    K1zero = R.K[1].n == 1
    if 2 in R.P and not K1zero:
        # rule for e_1: a non-cyclic 2-part if there is one
        if any(R.rank(R.M.span(R.mu[i]), R.M.span([]), 2) > 1 for i in range(1, R.n)) and R.kpj[1, 2] < 2:
            return False
        if 2 in R.C and any(R.M.ppart(R.m[i], 2) == 0 for i in range(R.n - 1)) and False:
            return False
    if K1zero and 2 in R.P and False:
        return False
    # Lemma 2.9
    for p in R.P:
        if R.K[R.n - 1].p(p) == R.K[1].p(p) and R.K[1].p(p) > 1 and R.kpj[1, p] >= R.ap[p] and R.kpj[1, p] >= 2:
            return False
    if R.P == [2] and R.n < 4:
        return False
    return max(R.a // 1 % 5 == 0, R.a % 7 == 0, R.a % 11 == 0)


def main():
    s0, cnt = int(sys.argv[1]), int(sys.argv[2])
    mode = sys.argv[4] if len(sys.argv) > 4 else 'all'
    global LIMIT
    if len(sys.argv) > 3:
        LIMIT = int(sys.argv[3])
    tot, ok, fails = Counter(), 0, 0
    for seed in range(s0, s0 + cnt):
        rng = random.Random(seed)
        case = {'parity': parity_case, 'combined': combined_case, 'twochange': twochange_case}.get(mode, random_case)(rng)
        if case is None:
            continue
        M, a, m, r0 = case
        R = Run(M, a, m, r0, rng)
        two = RunII(M, a, m, r0, rng) if (R.K[R.n - 1].n == M.size and all(R.rank(M.span(R.mu[i]), M.span([]), p) <= 1 for i in range(1, R.n) for p in R.P)) else None
        if two is None and not admissible(R):
            continue
        if two and (2 in R.P and (R.n % 2 or R.n < 3) or a % 5 and a % 7 and a % 11):
            continue
        try:
            if two:
                R = two
                if not R.world2():
                    continue
            else:
                R.world1()
            ok += 1
            tot.update(R.log)
        except Bad as e:
            fails += 1
            if fails <= 12:
                print('FAIL seed', seed, 'a', a, 'parts', M.parts, 'k', {j: [R.kpj[j, p] for p in R.P] for j in range(1, R.n)}, 'N', R.N, 'C', R.C, 'sigma', R.sigma, '|', e, dict(R.log), flush=True)
    for k in sorted(tot):
        print('   %-60s %d' % (k, tot[k]))
    print('built and walked: %d   failures: %d   COMPLETE' % (ok, fails))


if __name__ == '__main__':
    main()
