"""Rational checks for the dimension and the exclusion arguments."""
from sympy import (Matrix as M, I, Rational as Q, diag, eye, zeros, re, im,
                   kronecker_product, simplify, trace)

E = eye(2)
X = M([[0, 1], [1, 0]])
Y = M([[0, -I], [I, 0]])
Z = diag(1, -1)
a, b = I, (3+4*I)/5
U, V = diag(X, a*X), diag(Z, b*Z)


def realcol(zs):
    return M([f(z.expand()) for z in zs for f in [re, im]])


def df(h, g):
    u, v = I*U*h, I*V*g
    return realcol([trace(u), trace(v), trace(u.H*V + U.H*v)])


W = zeros(4)
hs = [kronecker_product(x, y) for x in [E, X, Y, Z] for y in [E, X, Y, Z]]
D = M.hstack(*(df(h, W) for h in hs), *(df(W, h) for h in hs))
r = D.rank()
assert D.shape == (6, 32) and r == 6
tests = [diag(x, zeros(2)) for x in [X, Z, Y]]
minor = M.hstack(*(df(h, W) for h in (tests[0], diag(zeros(2), X))),
                 *(df(W, h) for h in (tests[1], diag(zeros(2), Z))),
                 *(df(h, W) for h in (tests[2], diag(zeros(2), Y))))
assert minor.det() != 0
print("trace Jacobian rank", r, "six-direction determinant", minor.det())
# Kernel test on Bloch coordinates for both initiators.
for u, v in [(U, V), (U.T, V.T)]:
    cols = [realcol([trace(t*h) for t in (u, v, u.H*v)])
            for h in [diag(s, zeros(2)) for s in [X, Y, Z]] +
            [diag(zeros(2), s) for s in [X, Y, Z]]]
    assert M.hstack(*cols).rank() == 6
    assert all(simplify(trace(t)) == 0 for t in (u, v, u.H*v))

# Elimination at this point. Flip the sign on beta by X conjugation.
z = [1, I, -b]
weights = [Q(3, 12), Q(4, 12), Q(5, 12)]
for s in [1, -1]:
    rays = [M([1, s*t]) for t in z]
    effects = [p*(2*E-r*r.H) for p, r in zip(weights, rays)]
    assert (sum(effects, zeros(2))-E).applyfunc(simplify) == zeros(2)
    assert all((f*r).applyfunc(simplify) == zeros(2, 1)
               for f, r in zip(effects, rays))
    assert any((f*r).applyfunc(simplify) != zeros(2, 1)
               for f, r in zip(effects, reversed(rays)))
print("two non-hollow tests and two exclusion POVMs passed")
# Concrete qubit/ququart branch from Abdul-Hadi, section 5.
c, s = Q(3, 5), Q(4, 5)
i, j, k = I*Z, I*Y, I*X
T = [E.col_join(zeros(2)), (c*i).col_join(s*E),
     (c*j).col_join(s*(c*i+s*k))]
assert all(trace(x.H*y) == (2 if u == v else 0)
           for u, x in enumerate(T) for v, y in enumerate(T))
P = [x*x.H for x in T]
assert all(p*p == p and p.H == p for p in P)
# Try to express I as a linear combination of complementary projections.
flat = lambda A: A.reshape(16, 1)
assert M.hstack(*[flat(eye(4)-p) for p in P], flat(eye(4))).rank() == 4
# Independent general test: parameterize all three 2 by 2 effects.
R = [p[:, list(p.rref()[1])] for p in [eye(4)-v for v in P]]
span = M.hstack(*(flat(x*h*x.H) for x in R for h in [E, X, Y, Z]))
assert span.rank() < span.row_join(flat(eye(4))).rank()
print("quaternionic example: ranks", span.rank(), span.row_join(flat(eye(4))).rank())

# Block signs and noncommuting cases for the transverse lemma.
good = bad = 0
for u in range(1, 6):
    for v in range(1, 6):
        for t in [0, 1, 2]:
            C = diag(Q(u, 8), Q(v, 8))
            B = M([[4, t], [t, 5]])
            G = E.row_join(-C).col_join((-C).row_join(B+C))
            assert G.is_positive_definite
            A = G.inv()[:2, 2:]
            assert (A.H == A) == (B*C == C*B)
            if A.H == A:
                good += 1
            else:
                bad += 1
assert good == 35 and bad == 40
print("inverse cross block Hermitian / not Hermitian", good, bad)
