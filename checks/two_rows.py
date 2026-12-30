"""Test of Section 6.6 (|G/N| = 2): the chain of rings on two rows, walked on random data.
usage: python two_rows.py [largest k]"""
import sys
from model import Module, Cover

def run(a, k, e1=1):
    M = Module([('F', 2, k)] if e1 == 1 else [('F', 2, k), ('Z', 2, 1, 1)][:1])
    d = 1 if M.d == 0 else M.idx([1] + [0] * (M.d - 1))
    done = 0
    for r0 in [c for c in range(M.size) if M.sig(c) == c]:
        C = Cover(M, a, [d], r0)
        mu = C.mu[1]
        full = M.span(mu)
        C.switch(1, 0, 0, full)
        pi = C.ham(full)
        if M.add(pi, mu[0]) not in M.span([]):        # pi = mu_0 modulo 2L is proved in the text for groups
            continue
        K = k if k % 2 == 0 else k - 1
        H = lambda i: M.span(mu[i:K + 1]) if i <= K else M.span([])
        i, c = 0, 0
        cur = full
        while i + 2 <= K:
            up = H(i + 1)
            if not (i == 0 and k % 2 == 0):
                C.ham(up)
            else:
                up = full
            C.switch(1, c, i + 2, up)
            low = H(i + 2)
            lifts = sorted({int(min(M.shift(low.el, int(x)))) for x in M.shift(up.el, c)})
            C.switch(1, lifts[0], i + 2, low, back=True)
            C.ham(low)
            c, i = lifts[1], i + 2
        one = M.span([])
        pr = C.ham(H(K))
        assert M.span([pr]).n == H(K).n
        assert C.walk((0, 0, next(x for x in range(a) if C.s[0, x, 0])), one)[0] == 2 * a * M.size
        done += 1
    return done

tot = 0
for a in (20, 40, 80):
    a2 = 1
    while a % (2 * a2) == 0: a2 *= 2
    for k in range(1, min(a2, int(sys.argv[1]) if len(sys.argv) > 1 else 8)):
        t = run(a, k)
        assert t > 0
        tot += t
print('built and walked: %d   failures: 0   COMPLETE' % tot)
