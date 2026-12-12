"""Direct evaluation in a cubic compositum. Run with Python 3.9+."""

from functools import lru_cache, reduce
from operator import xor

import verify_arithmetic as base


# Reuse the checked binary base field and the nonsingular fixed columns.
# V^3+V+1 has its roots in GF(8) and none in GF(2^152). Thus a cubic
# extension suffices to contain GF(64). Pack three coefficients into an int.
d = base.DEG
mask = (1 << d) - 1
V = 1 << d
tau = V ^ base.omega
mul0 = base.mul


def parts(x):
    return x & mask, (x >> d) & mask, x >> (2*d)


@lru_cache(40000)
def mul(x, y):
    if not x or not y:
        return 0
    if (x | y) <= mask:
        return mul0(x, y)
    a, b, c = parts(x)
    p, q, r = parts(y)
    m3 = mul0(b, r) ^ mul0(c, q)
    m4 = mul0(c, r)
    low = mul0(a, p) ^ m3
    middle = mul0(a, q) ^ mul0(b, p) ^ m3 ^ m4
    high = mul0(a, r) ^ mul0(b, q) ^ mul0(c, p) ^ m4
    return low | (middle << d) | (high << (2*d))


def prod(xs):
    return reduce(mul, xs, 1)


def frob(x, steps):
    for _ in range(steps):
        x = mul(x, x)
    return x


def sigma(x):
    return frob(x, d)


@lru_cache(2048)
def inv(x):
    if x <= mask:
        return base.inv(x)
    conjugate = sigma(x)
    other = mul(conjugate, sigma(conjugate))
    norm = mul(x, other)
    assert 0 < norm <= mask
    result = mul(other, base.inv(norm))
    assert mul(x, result) == 1
    return result


def action(m, x):
    a, b, c, e = m
    p, q = x
    return mul(a, p) ^ mul(b, q), mul(c, p) ^ mul(e, q)


def bracket(x, y):
    return mul(x[0], y[1]) ^ mul(x[1], y[0])


def level(t):
    return (1, t, t ^ 1, mul(t, t ^ 1) ^ 1)


def twist(xs, j):
    return tuple(frob(x, j) for x in xs)


def det(rows):
    out = 1
    for i in range(len(rows)):
        p = next((j for j in range(i, len(rows)) if rows[j][i]), None)
        if p is None:
            return 0
        rows[i], rows[p] = rows[p], rows[i]
        out = mul(out, rows[i][i])
        pivot = inv(rows[i][i])
        for j in range(i+1, len(rows)):
            ratio = mul(rows[j][i], pivot)
            for k in range(i+1, len(rows)):
                rows[j][k] ^= mul(ratio, rows[i][k])
    return out


fixed = base.fixed_vectors((1, 2, 3, 4, 5, 6, 7, 9, 10))
prefactor = mul(base.omega, base.prod(base.power(base.F[i], 15) for i in range(1, 10)))
T = tuple(frob(tau, j) for j in range(6))
L = level(tau)


def primitive(nodes, vectors):
    """Rebuild the entire square alternating matrix on each call."""
    zs = base.beta + nodes
    vs = tuple(fixed) + vectors
    assert len(zs) == len(vs)
    rows = []
    powers = [1] * len(zs)
    for i in range(len(zs)):
        rows.append([mul(p, v[i % 2]) for p, v in zip(powers, vs)])
        powers = [mul(p, z) for p, z in zip(powers, zs)]
    denominator = prod(z ^ w for j, z in enumerate(zs) if j >= len(base.beta)
                       for w in zs[:j])
    return prod([prefactor, det(rows), inv(denominator)])


def evaluate(inputs):
    cols = tuple(action(base.W, action(twist(L, j), v)) for j, v in enumerate(inputs))
    return primitive(T, cols)


def show(x):
    return "(" + ", ".join(format(c, "x") for c in parts(x)) + ")"


def main():
    assert mul(mul(V, V), V) == V ^ 1
    assert len(set(T)) == 6 and frob(tau, 6) == tau
    assert tuple(map(sigma, T)) == T[2:] + T[:2]
    assert bracket(L[:2], L[2:]) == 1 and any(sigma(x) != x for x in L)
    print("GF(2^152)[V]/(V^3+V+1)  q=64  relative Frobenius cycles (0 2 4)(1 3 5)")
    print("Cubic coordinates in hex, ordered by 1, V, V^2")
    print("tau =", show(tau))
    name = "D"
    v = (tau, tau ^ 1)
    assert all(frob(c, 6) == c and sigma(c) != c for c in v)
    ratio = mul(v[0], inv(v[1]))
    assert sigma(ratio) != ratio
    value = evaluate(tuple(twist(v, j) for j in range(6)))
    assert value not in (0, 1) and value <= mask and sigma(value) == value
    print(f"{name} evaluated = {show(value)}  fixed=True")

    # The exponent of the second variable uniquely selects a subset
    # of the six columns. Exponent 1 selects column 0 alone.
    def coefficient(index):
        args = tuple(base.basis[int(j == index)] for j in range(6))
        return evaluate(args)

    coeff = coefficient(0)
    assert coeff > mask and sigma(coeff) != coeff
    assert sigma(coeff) == coefficient(2)
    assert sigma(sigma(coeff)) == coefficient(4) != coeff
    print(f"{name} coefficient of X^62 Y = {show(coeff)}  fixed=False")
    print("All descent checks passed.")


if __name__ == "__main__":
    main()
