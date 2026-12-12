"""Finite checks of selected arguments. Python 3.10+ and NumPy, no local inputs."""
from functools import reduce
from itertools import product
from math import sqrt
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions.")


def kron(*args):
    return reduce(np.kron, args)


def equal(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=2e-12)


I, X = np.eye(2), np.array([[0, 1], [1, 0]])
Z = np.diag([1, -1])
# Exact arithmetic on GF(4) with x^2=x+1, entries coded as c0+2*c1.
MUL = np.array([[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]], dtype=np.uint8)
INV = np.array([0, 1, 3, 2], dtype=np.uint8)


def dot(a, b):
    return np.bitwise_xor.reduce(MUL[a[:, :, None], b[None, :, :]], axis=1)


def rref(a):
    a = a.copy()
    pivots = []
    for col in range(a.shape[1]):
        t = len(pivots)
        nz = np.flatnonzero(a[t:, col])
        if not len(nz):
            continue
        r = t + nz[0]
        a[[t, r]] = a[[r, t]]
        a[t] = MUL[INV[a[t, col]], a[t]]
        coeff = a[:, col].copy()
        coeff[t] = 0
        a ^= MUL[coeff[:, None], a[t]]
        pivots.append(col)
    return a, pivots


def kernel_dual(eq):
    red, pivots = rref(eq)
    cols = [i for i in range(eq.shape[1]) if i not in pivots]
    dual = np.eye(eq.shape[1], dtype=np.uint8)[cols]
    ker = dual.copy()
    ker[:, pivots] = red[:len(pivots), cols].T
    return ker, dual


def projective_group():
    # List projective lines as [a:1], then [1:0]. Use the actual group action.
    pts = [(a, 1) for a in range(4)] + [(1, 0)]
    def line(x, y):
        return MUL[x, INV[y]] if y else 4
    for a, b, c, d in product(range(4), repeat=4):
        if MUL[a, d] ^ MUL[b, c] == 1:
            yield tuple(int(line(MUL[a, x] ^ MUL[b, y], MUL[c, x] ^ MUL[d, y]))
                        for x, y in pts)


def projective_triples():
    """Isolate promotion after descent. Synthetic one-point arrays, two cubes."""
    orbit = [(p[0], p[1], p[4]) for p in projective_group()]
    assert len(set(orbit)) == len(orbit) == 60
    assert all(len(set(t)) == 3 for t in orbit)
    collisions = [t for t in product(range(5), repeat=3) if len(set(t)) < 3]
    def triples(a, tuples):
        i, j, k = np.array(tuples).T
        return MUL[MUL[a[i, :, None, None], a[j, None, :, None]],
                   a[k, None, None, :]].reshape(len(tuples), 64)

    eye = np.eye(4, dtype=np.uint8)
    left = np.vstack((eye, np.ones((1, 4), dtype=np.uint8)))
    right = dot(left, eye ^ 1)
    grams, constraints = [], []
    for scale, change in [(1, eye), (2, np.array([[1, 2, 0, 3], [0, 1, 1, 0],
                                                  [0, 0, 1, 2], [0, 0, 0, 1]], dtype=np.uint8))]:
        inverse = rref(np.hstack([change, eye]))[0][:, 4:]
        f = MUL[scale, dot(left, change)]
        g = MUL[scale, dot(right, inverse.T)]
        assert not np.bitwise_xor.reduce(f, axis=0).any()
        assert not np.bitwise_xor.reduce(g, axis=0).any()
        assert np.array_equal(dot(f.T, g), MUL[MUL[scale, scale], eye])
        constraints.append(triples(f, collisions))
        grams.append(dot(triples(f, orbit).T, triples(g, orbit)))
        # scale^6=1 for every nonzero GF(4) scalar. Repeated-point terms matter.
        assert not np.array_equal(grams[-1], np.eye(64, dtype=np.uint8))
    z, y = kernel_dual(np.vstack(constraints))
    common = np.eye(len(z), dtype=np.uint8)
    assert len(z) > 0
    assert np.array_equal(dot(z, y.T), common)
    for eq, gram in zip(constraints, grams):
        assert not dot(eq, z.T).any()
        assert np.array_equal(dot(dot(z, gram), y.T), common)
    one, _ = kernel_dual(constraints[0])
    assert dot(constraints[1], one.T).any()
    print(f"Projective triples: SL2(4) order 60, two synthetic cubes, 64 labels")
    print(f"Kernel dimensions: first cube {len(one)}, common {len(z)}, both compressed Grams exact")


def access():
    """Two addresses, both source radicals map onto one memory radical."""
    plus = np.ones((2, 1)) / sqrt(2)
    zero = np.array([[1.], [0.]])
    had = (X + Z) / sqrt(2)
    # Physical order a0, a1, shared memory radical, auxiliary b, auxiliary radical.
    enc = kron(np.eye(4), plus, I, plus)
    bad = kron(np.eye(4), zero, I, plus)
    h = kron(np.eye(8), had, I)
    # Columns correspond to orthogonal reference states of the three logical bits.
    ref = np.diag(np.exp(1j * np.arange(8))) / sqrt(8)
    for addr in (0, 1):
        bit = 1 << (4 - addr)
        words = np.arange(32)
        # The write addition includes the auxiliary radical even when b=0.
        dest = words ^ ((words >> 1 & 1)*bit) ^ ((words & 1)*4)
        write = np.eye(32)[:, dest]
        read = h @ np.diag(1 - 2*((words & bit != 0) & (words & 2 != 0))) @ h
        cols = np.arange(8)
        logical_bit = 1 << (2 - addr)
        w = np.eye(8)[:, cols ^ ((cols & 1)*logical_bit)]
        r = np.eye(8)[:, cols ^ (cols & logical_bit != 0)]
        equal(write @ enc @ ref, enc @ w @ ref)
        equal(read @ enc @ ref, enc @ r @ ref)
        equal(write @ read @ write @ enc @ ref, enc @ w @ r @ w @ ref)
        assert np.linalg.norm(write @ bad @ ref - bad @ w @ ref) > .9
    # Initialize the same radical twice. Each source is measured in Fourier basis.
    add = np.eye(4)[:, [0, 3, 2, 1]]
    amplitudes = []
    for start in (zero, plus):
        for answer in (0, 1):
            branch = kron(I, had[answer]) @ add @ kron(start, plus)
            amplitudes.append(np.linalg.norm(branch)**2)
            if np.linalg.norm(branch) > 1e-10:
                corrected = Z @ branch if answer else branch
                equal(corrected / np.linalg.norm(branch), plus)
    equal(amplitudes, [.5, .5, 1, 0])
    print("Access: two coherent swaps with reference, overlapping radicals, bare control fails")


def binary_span(rows):
    basis = {}
    for row in rows:
        while row:
            j = row.bit_length()
            if j not in basis:
                basis[j] = row
                break
            row ^= basis[j]
    return list(basis.values())


def purification():
    """Finite sum/intersection with prescribed W'. No asymptotic threshold test."""
    # One basis vector consists of a finite point and infinity in the augmentation.
    mats = [[((1 << p[i]) ^ (1 << p[4])) & 15 for i in range(4)]
            for p in projective_group()]
    spread = [sum(((w >> i) & 1) << (4*i) for i in range(4)) for w in range(16)]
    action = [[spread[x] * y for x in a for y in b] for a, b in product(mats, repeat=2)]
    assert len(action) == 3600
    assert all(len(binary_span(g)) == 16 for g in action)
    # Four 16-bit bands in W^I. First is free, second initially has dimension 12.
    # The last two carry a sparse correlation and an extra third-band generator.
    def image(g):
        return (g + [x << 16 for x in g[4:]]
                + [(g[3] << 32) ^ (g[0] << 48), g[0] << 32])
    identity = [1 << i for i in range(16)]
    base = image(identity)
    assert len(binary_span(base)) == 30
    desired = (1 << 32) - 1
    # Pick a translate filling both dense bands by summation.
    g = max(action, key=lambda h: len(binary_span((x & desired) for x in base + image(h))))
    y = binary_span(base + image(g))
    assert len(binary_span(y + [1 << i for i in range(32)])) == len(y)
    # P kills all but the first coordinate of band three. B kills the rest.
    p_mask = desired | (1 << 32) | (65535 << 48)
    def translate(h):
        hg = [reduce(int.__xor__, (h[i] for i in range(16) if x >> i & 1)) for x in g]
        return binary_span(x & p_mask for x in image(h) + image(hg))
    py = translate(identity)
    assert len(py) < len(y)
    # Select a translate annihilating every common fourth-band value.
    tail = [x >> 48 for x in py]
    def residual(space):
        other = [x >> 48 for x in space]
        return len(binary_span(tail)) + len(binary_span(other)) - len(binary_span(tail + other))
    options = [translate(h) for h in action]
    assert min(map(residual, options)) == 0
    hp = next(z for z in options if not residual(z) and len(binary_span(z + [1 << 32])) == len(z))
    common = len(py) + len(hp) - len(binary_span(py + hp))
    assert common == 33
    # Both images contain W'^I plus one killed coordinate, proving equality.
    for space in (py, hp):
        assert len(binary_span(space + [1 << i for i in range(33)])) == len(space)
    print("Purification: 3600 tensor actions, dim X=30, sum=%d, projected intersection=33, final=32" % len(y))


if __name__ == "__main__":
    projective_triples()
    access()
    purification()
