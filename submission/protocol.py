"""Independent floating point probes of Theorem 1 and the three-group protocol."""
import numpy as np
from itertools import combinations

rng = np.random.default_rng(90339)
adj = lambda x: x.conj().T
I = np.eye(2)
pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
pairs = list(combinations(range(3), 2))
errs = []


def spin(r):
    return np.einsum("i,ijk->jk", r, pauli)


def su(x):
    return x[0]*I+1j*spin(x[1:])


def rows(g):
    return np.array([[(np.trace(p @ adj(g[i]) @ g[j])/2).imag
                      for p in pauli] for i, j in pairs])


def directions(a, b):
    # Solve via a real null basis and restrict the difference of squared norms.
    _, _, vh = np.linalg.svd(np.c_[a, b])
    n = vh[3:].T
    w, u = np.linalg.eigh(n[:3].T @ n[:3]-n[3:].T @ n[3:])
    assert w[0] < 1e-10 and w[-1] > -1e-10
    if max(abs(w)) < 1e-10:
        h = u[:, 0]
    else:
        h = np.sqrt(max(0, w[-1]))*u[:, 0]+np.sqrt(max(0, -w[0]))*u[:, -1]
    t = n @ h
    t *= np.sqrt(2)/np.linalg.norm(t)
    return t[:3], t[3:]


def hollow(a, b, z, x, y):
    f = np.linalg.eigh(spin(x))[1]
    g = np.linalg.eigh(spin(y))[1]
    h = np.block([[f, f], [g, -g]])/np.sqrt(2)
    errs.append(np.linalg.norm(adj(h) @ h-np.eye(4)))
    zero = np.zeros((2, 2))
    gates = [np.block([[r, zero], [zero, t*s]]) for r, s, t in zip(a, b, z)]
    for i, j in pairs:
        c = adj(gates[i]) @ gates[j]
        errs.extend([abs(np.trace(c)), np.max(abs(np.diag(adj(h) @ c @ h)))])


def frame():
    return np.linalg.qr(rng.normal(size=(4, 4)))[0]


for _ in range(100):
    # One group. Make a Gram matrix whose off-diagonal signs can be flipped.
    c = np.eye(3)+rng.uniform(-.12, .12, size=(3, 3))
    c = c+c.T
    np.fill_diagonal(c, 1.)
    a = [su(v) for v in np.linalg.cholesky(c) @ frame()[:3]]
    b = [su(v) for v in np.linalg.cholesky(2*np.eye(3)-c) @ frame()[:3]]
    hollow(a, b, [1]*3, *directions(rows(a), rows(b)))
    # Two groups, with generic block orientations.
    t = rng.uniform(.05, .95)
    p, q = frame(), frame()
    s = np.sqrt(1-t*t)
    a = [su(p[0]), su(t*p[0]+s*p[1]), su(p[2])]
    b = [su(q[0]), su(-t*q[0]+s*q[1]), su(q[2])]
    hollow(a, b, [1, 1, 1j], rows(a)[0]/s, -rows(b)[0]/s)
    # Three groups in the reduced Pauli form. Verify the actual
    # surviving Alice vectors for every Bob outcome.
    z = np.exp(1j*rng.uniform(-np.pi, np.pi, size=3))
    dep = np.linalg.svd(np.array([z.real, z.imag]))[2][-1]
    z *= np.sign(dep*dep[0])
    prob = abs(dep)/sum(abs(dep))
    gates = [I, pauli[0], pauli[2]]
    for sign in (1, -1):
        v = np.column_stack([np.ones(3), sign*z])/np.sqrt(2)
        f = np.column_stack([np.ones(3), -sign*z])/np.sqrt(2)
        errs.append(np.linalg.norm(2*sum(t*np.outer(w, w.conj())
                                       for t, w in zip(prob, f))-I))
        for i, w in enumerate(f):
            overlap = v @ w.conj()
            errs.append(abs(overlap[i]))
            j, h = [b for b in range(3) if b != i]
            for op in pauli:
                if abs(np.trace(op @ gates[j] @ adj(gates[h]))) < 1e-9:
                    break
            for x in np.linalg.eigh(op)[1].T:
                vectors = [a*(x.conj() @ u) for a, u in zip(overlap, gates)]
                errs.append(abs(np.vdot(vectors[j], vectors[h])))
assert max(errs) < 1e-9
print("100 triples per phase regime;", len(errs), "residuals below 1e-9")
