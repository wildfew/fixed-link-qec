"""Exact checks for Sections B.4 and E.8. Python 3.10+, standard library only."""

from functools import cache
from hashlib import shake_256
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("Run without -O to enable all checks.")


# Binary polynomials are integers with coefficient i stored in bit i.
def remainder(a, b):
    while (shift := a.bit_length() - b.bit_length()) >= 0:
        a ^= b << shift
    return a


def gcd(a, b):
    while b:
        a, b = b, remainder(a, b)
    return a


def irreducible(p):
    """A reducible polynomial has a prime factor of degree at most deg(p)/2."""
    x = 2
    for _ in range((p.bit_length() - 1) // 2):
        square = sum(1 << (2*i) for i in range(x.bit_length()) if x >> i & 1)
        x = remainder(square, p)
        if gcd(x ^ 2, p) != 1:
            return False
    return True


def binary_product(factors):
    a = 1
    for b in factors:
        c = 0
        while b:
            bit = b & -b
            c ^= a << (bit.bit_length() - 1)
            b ^= bit
        a = c
    return a


def even_part(p):
    return sum(((p >> j) & 1) << (j//2) for j in range(0, p.bit_length(), 2))


# GF(2^16). Multiplication by X generates the full nonzero group.
MOD = 0x1100B
MASK = 65535


def tables():
    assert irreducible(MOD)
    log = [-1] * (MASK + 1)
    exp = []
    a = 1
    for i in range(MASK):
        assert log[a] == -1
        exp.append(a)
        log[a] = i
        a = (a << 1) ^ (MOD if a >> 15 else 0)
    assert a == 1
    return log, exp * 2


LOG, EXP = tables()


def conjugate(f, j):
    """Coefficient Frobenius, with t fixed."""
    return [EXP[(LOG[a] << j) % MASK] if a else 0 for a in f]


def multiply(f, g):
    h = [0] * (len(f) + len(g) - 1)
    terms = [(i, LOG[a]) for i, a in enumerate(f) if a]
    for j, b in enumerate(g):
        if b:
            u = LOG[b]
            for i, v in terms:
                h[i+j] ^= EXP[u+v]
    return h


def prime(m, index):
    """Take the indexed irreducible norm of a deterministic degree-m seed.

    Its roots are a full binary orbit. Those of the seed form one residue
    class of Frobenius indices modulo 16, since the seed is over GF(2^16).
    """
    for counter in range(10000):
        stream = shake_256(f"{m}/{counter}".encode("ascii")).digest(2*m)
        a = [stream[2*i] + 256*stream[2*i+1] for i in range(m)] + [1]
        for j in (1, 2, 4):
            a = multiply(a, conjugate(a, j))
        b = conjugate(a, 8)
        coeffs = multiply(a, b)
        assert set(coeffs) <= {0, 1}
        p = sum(v << i for i, v in enumerate(coeffs))
        if irreducible(p):
            if index == 0:
                return p, a, b
            index -= 1
    raise AssertionError("Seed search exhausted")


def row_rank(rows, width):
    """Gaussian elimination over GF(2^16) with one integer per row.

    Each 16-bit lane holds one coefficient. The current column is always
    in the low lane. Tabulate scalar products of a pivot four bits at a
    time, using only shifts and XORs for the field arithmetic on rows.
    """
    high = ((1 << (16*width)) - 1) // MASK << 15

    def times_x(row):
        carry = row & high
        # Each bit of carry becomes an isolated unit in its own lane.
        return ((row ^ carry) << 1) ^ ((carry >> 15) * (MOD ^ (1 << 16)))

    rank = 0
    for _ in range(width):
        pos = next((j for j, r in enumerate(rows) if r & MASK), None)
        if pos is None:
            rows = [r >> 16 for r in rows]
            continue
        v = rows.pop(pos)
        inv = EXP[MASK - LOG[v & MASK]]
        pivot = 0
        while inv:
            if inv & 1:
                pivot ^= v
            inv >>= 1
            v = times_x(v)
        assert pivot & MASK == 1
        tabs = []
        for _ in range(4):
            table = [0]
            for _ in range(4):
                table += [u ^ pivot for u in table]
                pivot = times_x(pivot)
            tabs.append(table)
        a, b, c, d = tabs
        for i, r in enumerate(rows):
            u = r & MASK
            if u:
                r ^= a[u & 15] ^ b[(u >> 4) & 15] ^ c[(u >> 8) & 15] ^ d[u >> 12]
                assert r & MASK == 0
            rows[i] = r >> 16
        rank += 1
    assert not any(rows)
    return rank


def period_test(primes):
    ps, lower, upper = zip(*primes)
    p, q, r = [binary_product(ps[j:j+3]) for j in (0, 3, 6)]
    common = gcd(even_part(binary_product([p, q])), even_part(binary_product([p, r])))
    n = sum(x.bit_length() - 1 for x in ps) // 2
    assert n == 936
    rows = []
    for v, eps in enumerate((0, 0, 1, 1)):
        Q = [1]
        for i in range(9):
            half = lower if v in (0, 1+i//3) else upper
            Q = multiply(Q, half[i])
        assert len(Q) == n + 1 and Q[-1] == 1
        packed = sum(a << (16*j) for j, a in enumerate(Q))
        rows.extend(packed << (16*(2*j+eps)) for j in range(n//2))
    assert len(rows) == 2*n
    rank = row_rank(rows, 2*n)
    print(f"gcd={common:#x}  row rank={rank}/{2*n}", flush=True)
    return common, rank


def check_period():
    print("h=8  M0=8  n_Delta=936  field modulus=0x1100b")
    primes = [prime(m, 0) for m in range(9, 18)]
    for i, (p, _, _) in enumerate(primes):
        print(f"p{i+1}  degree={p.bit_length()-1}  mask={p:#x}")
    assert period_test(primes) == (1, 1872)
    primes[-1] = prime(17, 2)
    print(f"Control: replace p9 by degree=272  mask={primes[-1][0]:#x}")
    assert period_test(primes) == (3, 1871)


# Independent small test of the equations for z, p_H and r_H only.
# All binary linear maps below are lists of columns packed as integers.
def support(x):
    while x:
        b = x & -x
        yield b.bit_length() - 1
        x ^= b


def apply(cols, x):
    result = 0
    for i in support(x):
        result ^= cols[i]
    return result


def transpose(cols, m):
    rows = [0] * m
    for i, col in enumerate(cols):
        for j in support(col):
            rows[j] |= 1 << i
    return rows


def torus():
    """Boundary matrices of the binary cubical torus (Z/3)^4."""
    vertices = list(product(range(3), repeat=4))
    cells = [[(v, dirs) for v in vertices for dirs in combinations(range(4), j)]
             for j in range(5)]
    for lower, upper in zip(cells, cells[1:]):
        index = {face: i for i, face in enumerate(lower)}
        boundary = []
        for v, dirs in upper:
            col = 0
            for i in dirs:
                facet = tuple(j for j in dirs if j != i)
                w = list(v)
                w[i] = (w[i] + 1) % 3
                col |= (1 << index[v, facet]) | (1 << index[tuple(w), facet])
            boundary.append(col)
        yield boundary


def section(cols):
    """Pivot section J. Extend on nonpivot unit vectors by zero."""
    pivots = {}

    def solve(y):
        x = residual = 0
        while y:
            i = y.bit_length() - 1
            if i in pivots:
                b, a = pivots[i]
                y ^= b
                x ^= a
            else:
                residual ^= 1 << i
                y ^= 1 << i
        return x, residual

    for i, col in enumerate(cols):
        x, r = solve(col)
        if r:
            pivots[r.bit_length() - 1] = r, x ^ (1 << i)
    assert all(apply(cols, solve(y)[0]) == y for y in cols)
    return solve, len(pivots)


def errors(n):
    yield 0
    for i in range(n):
        yield 1 << i
    for i, j in combinations(range(n), 2):
        yield (1 << i) | (1 << j)


def check_repair(name, H, T, stabilizers):
    """Finite lookup fillings through weight two. No local descent here."""
    n, m = len(H), len(T)
    assert all(apply(T, col) == 0 for col in H)
    assert all(apply(H, col) == 0 for col in stabilizers)
    solve, rank = section(H)
    J = cache(solve)  # Many reports lead to the same repaired vector.
    S, stabilizer_rank = section(stabilizers)
    assert n - rank - stabilizer_rank == 6
    FT, FH = {}, {}
    for e in errors(m):
        FT.setdefault(apply(T, e), e)
    for x in errors(n):
        FH.setdefault(apply(H, x), x)

    def repair(y):
        return y ^ FT.get(apply(T, y), 0)

    # One dense preparation record and one representative of a nonzero
    # logical class. Both are determined before the error loops.
    seed = int.from_bytes(shake_256(name.encode("ascii")).digest(61), "little")
    data = seed & ((1 << n) - 1)
    s = apply(H, data)
    word = data ^ J(s)[0]
    assert s.bit_count() > m // 3 and apply(H, word) == 0 and S(word)[1]
    representatives = {}
    exact = shifted = obstructed = 0
    for e in errors(m):
        z = repair(s ^ e)
        diff = z ^ s
        assert not apply(T, diff)
        prep, residual = J(z)
        if residual:
            # Two edges repaired to the third in a periodic row, or the
            # corresponding dual triple. Certify nonmembership by elimination.
            assert diff.bit_count() == 3 and J(diff)[1] == residual
            obstructed += 1
            continue
        f = FH[diff]
        assert f.bit_count() <= 1
        assert apply(H, prep) ^ s == apply(H, f) == diff
        representatives.setdefault(diff, e)
        if f:
            shifted += 1
        else:
            exact += 1
    assert (exact, shifted, obstructed) == (50869, 1458, 324)
    assert set(representatives) == {0, *H}

    # For a fixed x the repaired input to FH depends on e only through
    # diff, since TH=0. Exercise every attained legal diff for all |x|<=1.
    refresh = 0
    single_errors = [(0, 0)] + [(1 << i, col) for i, col in enumerate(H)]
    for diff, e in representatives.items():
        for x, hx in single_errors:
            z = repair(hx ^ e)
            assert z == hx ^ diff and x ^ FH[z] == FH[diff]
            refresh += 1
    readout = 0
    for x in errors(n):
        z = repair(apply(H, x))
        recovered = word ^ x ^ FH[z]
        assert S(recovered ^ word)[1] == 0
        readout += 1
    print(f"{name}  n={n}  checks={m}  rank(H)={rank}  dense weight={s.bit_count()}")
    print(f"  preparation: unchanged={exact}  one-face witness={shifted}  "
          f"closed outside im(H)={obstructed}")
    print(f"  refresh (x,diff) pairs={refresh}  clean-report readout errors={readout}")


def check_interfaces():
    d1, d2, d3, d4 = torus()
    print("Separate interface check only: side-three four-torus, lookup fillings")
    check_repair("boundary", d2, d1, d3)
    check_repair("coboundary", transpose(d3, 486), transpose(d4, 324), transpose(d2, 324))


if __name__ == "__main__":
    check_period()
    check_interfaces()
    print("All checks passed.")
