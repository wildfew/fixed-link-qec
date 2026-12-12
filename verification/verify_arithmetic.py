"""Exact, deterministic local checks. Sections B.2, C.1-C.2 and H.4."""

from functools import lru_cache, reduce
from itertools import combinations, product
from operator import xor

if not __debug__:
    raise RuntimeError("Run without -O so that all assertions are checked.")


# Bit i is the coefficient of X^i. Use one field for all nine fixed
# directions, the interpolation orbit and both varying levels.
DEG = 152
ORDER = 1 << DEG
LOW = 0x4D
MOD = ORDER | LOW


def remainder(x, p):
    while x.bit_length() >= p.bit_length():
        x ^= p << (x.bit_length() - p.bit_length())
    return x


def gcd(x, y):
    while y:
        x, y = y, remainder(x, y)
    return x


def check_modulus():
    # Rabin's test using raw polynomial squaring, independent of mul().
    x = 2
    for i in range(1, DEG + 1):
        x = remainder(sum(((x >> j) & 1) << (2*j) for j in range(DEG)), MOD)
        if i in (DEG // 2, DEG // 19):
            assert gcd(x ^ 2, MOD) == 1
    assert x == 2


@lru_cache(16384)
def expand(x):
    return int.from_bytes(bytes(int(c) for c in bin(x)[2:]), 'big')


PARITY = bytes(48 + (j & 1) for j in range(256))


@lru_cache(65536)
def mul(x, y):
    if not x or not y:
        return 0
    if x == 1 or y == 1:
        return x * y
    # Kronecker substitution. Each convolution coefficient is <= 152,
    # so integer multiplication cannot carry between adjacent bytes.
    conv = expand(x) * expand(y)
    z = int(conv.to_bytes(2*DEG, 'big').translate(PARITY), 2)
    for _ in range(2):
        high = z >> DEG
        z = (z & (ORDER - 1)) ^ high ^ (high << 2) ^ (high << 3) ^ (high << 6)
    return z


def power(x, n):
    y = 1
    while n:
        if n & 1:
            y = mul(y, x)
        x, n = mul(x, x), n >> 1
    return y


@lru_cache(4096)
def inv(x):
    assert x
    a, b, u, v = x, MOD, 1, 0
    while a != 1:
        if a < b:
            a, b, u, v = b, a, v, u
        j = a.bit_length() - b.bit_length()
        a ^= b << j
        u ^= v << j
    assert mul(x, u) == 1
    return u


def prod(xs):
    return reduce(mul, xs, 1)


def orbit(x):
    out = [x]
    while True:
        x = mul(x, x)
        if x == out[0]:
            return tuple(out)
        assert len(out) < DEG
        out.append(x)


def van(nodes):
    return prod(x ^ y for x, y in combinations(nodes, 2))


def poly(nodes, z):
    return prod(x ^ z for x in nodes)


def subfield_generator(r):
    assert DEG % r == 0
    for i in range(2, ORDER):
        a = power(i, (ORDER - 1) // (2**r - 1))
        if len({power(a, j) for j in range(2**r - 1)}) == 2**r - 1:
            return a
    raise ValueError("No generator")


check_modulus()
u = subfield_generator(8)
F = [power(u, i) for i in range(255)] + [0]  # Exponent 255 denotes zero.
assert len(set(F)) == 256
omega = F[85]
W = (1, omega, 1, mul(omega, omega))
basis = ((1, 0), (0, 1))


def dot(a, b):
    return mul(a[0], b[0]) ^ mul(a[1], b[1])


def bracket(a, b):
    return dot(a, b[::-1])


def apply(m, x):
    return dot(m[:2], x), dot(m[2:], x)


def frob(x, j):
    return tuple(power(a, 1 << j) for a in x)


def level(z):
    # Product of nontrivial lower and upper shears.
    return (1, z, z ^ 1, 1 ^ mul(z, z ^ 1))


def columns(nodes, vectors, n):
    """Evaluate all n alternating rows on every given column."""
    out = []
    for z, (x, y) in zip(nodes, vectors):
        z2 = mul(z, z)
        y = mul(y, z)
        col = []
        while len(col) < n:
            col.extend((x, y))
            x, y = mul(x, z2), mul(y, z2)
        out.append(col[:n])
    return out


def eliminate(cols, stop):
    """Pivot only in the first stop columns. Allow singular prefixes."""
    rows = list(map(list, zip(*cols)))
    rank, scale = 0, 1
    for i in range(stop):
        pivot = next((j for j in range(rank, len(rows)) if rows[j][i]), None)
        if pivot is None:
            continue
        rows[pivot], rows[rank] = rows[rank], rows[pivot]
        lead = rows[rank][i]
        scale = mul(scale, lead)
        row = [mul(inv(lead), x) for x in rows[rank][i:]]
        for j in range(rank + 1, len(rows)):
            fac = rows[j][i]
            if fac:
                rows[j][i:] = [x ^ mul(fac, y) for x, y in zip(rows[j][i:], row)]
        rank += 1
    if rank < stop:
        scale = 0
    return scale, [row[stop:] for row in rows[stop:]]


def det(cols):
    return eliminate(cols, len(cols))[0]


def raw(nodes, vectors):
    assert len(nodes) == len(vectors)
    return det(columns(nodes, vectors, len(nodes)))


def fixed_nodes():
    seen = set()
    for x in F:
        cycle = orbit(x)
        if len(cycle) == 8 and x not in seen:
            seen.update(cycle)
            yield cycle[:4]


beta = sum(list(fixed_nodes())[:9], ())
n = len(beta)
assert n == 36 and len(set(beta)) == n


def fixed_vectors(labels):
    return [apply(W, frob((1, F[k]), j)) for k in labels for j in range(4)]


def primitive(fixed, prefactor, blocks):
    """Batch the row operations common to several raw determinants.

    Each block gives allowed appended nodes. All supplied vectors are
    already in split coordinates. The determinant includes the fixed
    columns even when their leading n by n minor is singular.
    """
    nodes = list(dict.fromkeys(z for block in blocks for z in block))
    size = n + len(blocks)
    first = columns(beta, fixed, size)
    extra = columns([z for z in nodes for _ in basis], basis * len(nodes), size)
    scale, rows = eliminate(first + extra, n)
    tails = list(zip(*rows))
    reduced = {z: tails[2*i:2*i+2] for i, z in enumerate(nodes)}
    common = mul(scale, prefactor)

    def evaluate(zs, vs):
        assert len(zs) == len(vs) == len(blocks)
        cols = []
        for z, (a, b) in zip(zs, vs):
            c, d = reduced[z]
            cols.append([mul(a, x) ^ mul(b, y) for x, y in zip(c, d)])
        denominator = mul(van(zs), prod(poly(beta, z) for z in zs))
        value = mul(mul(common, det(cols)), inv(denominator))
        if zs not in checked:
            # Cross-check the first instance of each list without batching.
            assert mul(value, denominator) == mul(
                prefactor, raw(beta + zs, fixed + list(vs)))
            checked.add(zs)
        return value

    checked = set()
    return evaluate


def varying(r):
    tau = F[255 // (2**r - 1)]
    field = [0] + [power(tau, i) for i in range(2**r - 1)]
    vectors = list(product(field, repeat=2))[1:]
    group = [(a, b, c, d) for a, b, c, d in product(field, repeat=4)
             if mul(a, d) ^ mul(b, c) == 1]
    assert len(group) == 2**r * (4**r - 1)
    return orbit(tau), field, vectors, group


def fibre(r, last):
    T, _, _, _ = varying(r)
    aux = orbit(2)
    assert len(T) == r and len(aux) > 4*n + 2
    assert van(beta + aux + T)
    fixed = fixed_vectors((1, 2, 3, 4, 5, 6, 7, 9, last))
    frame = prod(power(F[i], 15) for i in range(1, 10))
    chi = omega
    prefactor = mul(frame, chi)
    A = mul(prefactor, raw(beta, fixed))
    actual = [tuple(mul(power(F[i//4+1], 1 << (i % 4)), x) for x in v)
              for i, v in enumerate(fixed)]
    assert A == mul(chi, raw(beta, actual))
    assert frame != 1 and chi != 1
    assert (A == 0) == (last == 17)

    # The same auxiliary orbit and coefficients serve all fixtures.
    subset = aux[:4*n+1]
    weights = []
    for a in subset:
        s = mul(a, a)
        denominator = prod(a ^ b for b in subset if b != a)
        weights.append(prod([power(poly(beta, a), 2), poly(beta, s), inv(denominator)]))
    single = primitive(fixed, prefactor, [aux])
    def arguments(z, j, x):
        return apply(W, apply(frob(level(z), j), x))

    def coefficients(z):
        return [tuple(single((a,), (arguments(z, j, e),)) for e in basis)
                for j, a in enumerate(aux)]

    rows = coefficients(aux[0])
    ks = [bracket(frob(rows[j], 1), rows[j+1]) for j in range(len(subset))]
    interpolation = reduce(xor, map(mul, weights, ks))
    assert interpolation == power(A, 3)

    # Compare changes of the auxiliary lift at both ends of each contraction.
    other = coefficients(aux[0] ^ 1)
    assert ks == [bracket(frob(other[j], 1), other[j+1]) for j in range(len(subset))]

    print(f"q={2**r}  A={A:x}  interpolation=A^3  nonzero K_s={sum(k != 0 for k in ks)}")


def endpoint(index):
    # Build a monic generator of the specified prime by matching the two
    # pieces f*fbar and t*g*gbar at a degree-eight root.
    theta = power(beta[index*4], 2)
    roots = orbit(theta)
    assert len(roots) == 8
    lower, upper = roots[:4], roots[4:]
    def evaluate(coeff, t):
        a = 0
        for c in reversed(coeff):
            a = mul(a,t) ^ c
        return a
    def bar(coeff):
        return tuple(mul(c,c) for c in coeff)
    def norm(coeff):
        return mul(evaluate(coeff,theta),evaluate(bar(coeff),theta))
    coeffs = list(product((0,1,omega,omega^1), repeat=4))
    possible = {mul(theta,norm(g)):g for g in coeffs}
    f = next(a+(1,) for a in coeffs if a[0]==omega and norm(a+(1,)) in possible)
    g = possible[norm(f)]
    def quaternion(z):
        t = mul(z,z)
        return (evaluate(f,t), mul(z,evaluate(g,t)),
                mul(z,evaluate(bar(g),t)), evaluate(bar(f),t))
    def adj(B):
        return B[3], B[1], B[2], B[0]

    def sqrt(x):
        return power(x, 128)  # Only for the degree-eight subfield.

    # This monic norm has degree eight and a root of exact degree eight.
    # Compare its evaluations to the root product on the entire subfield.
    for t in F:
        B = quaternion(sqrt(t))
        assert bracket(B[:2], B[2:]) == poly(roots, t)

    B = quaternion(sqrt(theta))
    a = apply(B, basis[0])
    d = (0, inv(a[0]))
    assert bracket(a, d) == 1
    b = apply(adj(B), d)
    kappa = prod(mul(sqrt(t), prod(t ^ v for v in roots if v != t)) for t in upper)
    assert kappa
    trials = nonzero = 0
    for scale in (1, F[17]):
        source, target = [], []
        for j, t in enumerate(roots):
            # Reconstruct conjugate chart columns with the odd-index swap.
            x = frob(tuple(mul(scale, v) for v in a), j)
            y = frob(tuple(mul(inv(scale), v) for v in b), j)
            if j % 2:
                x, y = x[::-1], y[::-1]
            G = adj(quaternion(sqrt(t)))
            assert G == tuple(mul(v, w) for v in y for w in x[::-1])
            source.append(x)
            target.append(y)
        for swap in (False, True):
            def orient(vs):
                return [v[::-1] if swap else v for v in vs]

            character = omega ^ int(swap)
            assert raw(tuple(map(sqrt, roots)), orient(target)) == character
            for count in (0,1,2):
                other = [i for i in range(9) if i != index]
                extra_nodes = tuple(z for i in other for z in beta[4*i:4*i+4])
                free = next(c for c in fixed_nodes() if c[0] not in beta)
                extra_nodes += free[:count]
                src_nodes = tuple(map(sqrt, lower)) + extra_nodes
                dst_nodes = tuple(map(sqrt, upper)) + extra_nodes
                extra = fixed_vectors(tuple(i+1 for i in other))
                extra.extend(apply(W, (1,F[25+j])) for j in range(count))
                for force_zero in ([False, True] if count else [False]):
                    src = orient(source[:4] + extra)
                    if force_zero:
                        # Linearity in the final column gives a genuine
                        # nonzero input vector on the vanishing locus.
                        v = tuple(raw(src_nodes, src[:-1] + [e]) for e in basis[::-1])
                        assert any(v)
                        src[-1] = v
                    dst = orient(target[4:])
                    factor = mul(character, kappa)
                    for z, v in zip(extra_nodes, src[4:]):
                        t = mul(z, z)
                        norm = sqrt(poly(roots, t))
                        G = adj(quaternion(z))
                        if swap:
                            G = G[::-1]
                        dst.append(tuple(mul(x, inv(norm)) for x in apply(G, v)))
                        factor = prod([factor, poly(upper, t), inv(norm)])
                    start, end = raw(src_nodes, src), raw(dst_nodes, dst)
                    assert (start == 0) == force_zero
                    assert end == mul(factor, start)
                    if start:
                        assert end != mul(mul(factor, inv(character)), start)
                        nonzero += 1
                    trials += 1
    print(f"transport axis={index+1}  N=36..38  both swaps  two scales  trials={trials}  nonzero={nonzero}  "
          f"zero={trials-nonzero}  kappa={kappa:x}")


def group_ring(r):
    """Expand (H3) in the binary group algebra, before any representation."""
    T, field, _, group = varying(r)
    identity = {(1, 0, 0, 1)}
    w = {(0, 1, 1, 0)}

    def multiply(left, right):
        out = set()
        for a, b, c, d in left:
            for x, y, z, t in right:
                out ^= {(mul(a, x) ^ mul(b, z), mul(a, y) ^ mul(b, t),
                         mul(c, x) ^ mul(d, z), mul(c, y) ^ mul(d, t))}
        return out

    U = diagonal = identity
    for j in range(r):
        U = multiply(U, identity | {(1, power(T[0], j), 0, 1)})
        diagonal = multiply(diagonal, identity | {(T[j], 0, 0, inv(T[j]))})
    diagonal = diagonal ^ identity
    assert len(U) == len(field) and len(diagonal) == len(field) - 1
    answer = multiply(identity ^ multiply(U, w), multiply(diagonal, U))
    assert answer == set(group)
    print(f"(H3)  q={2**r:2}  group-algebra support={len(answer)}")



if __name__ == '__main__':
    print(f"GF(2^152) modulus={MOD:x} u={u:x} omega={omega:x}", flush=True)
    for index in range(9):
        endpoint(index)
    print(f"Fibre tests n={n} auxiliary degree={DEG} interpolation points={4*n+1}", flush=True)
    fibre(2, 10)
    fibre(2, 17)
    fibre(4, 10)
    group_ring(2)
    group_ring(4)
    print("All arithmetic checks passed.")
