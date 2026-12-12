"""Finite checks of Sections H.2 and E.6. Python 3.9+, standard library only."""

from collections import Counter
from itertools import permutations, product

if not __debug__:
    raise RuntimeError("Run without -O so that the assertions are checked.")


V = tuple(range(4))  # bit masks for F_2^2


def tensor(mask):
    """Bit 4i+2j+k is T(e_i,e_j,e_k). Tabulate all 64 inputs."""
    entries = [(i, j, k) for i, j, k in product(range(2), repeat=3)
               if (mask >> (4*i + 2*j + k)) & 1]
    return {(a, b, c): sum((a >> i) & (b >> j) & (c >> k) & 1
                           for i, j, k in entries) % 2
            for a, b, c in product(V, repeat=3)}


def product_kernel(T, a0, b0):
    """Compute the kernel in A using the two identifications with C*."""
    def row(a, b):
        return T[a, b, 1] + 2*T[a, b, 2]

    alpha = {a: row(a, b0) for a in V}
    beta = {b: row(a0, b) for b in V}
    assert set(alpha.values()) == set(beta.values()) == set(V)
    mu = {(alpha[a], beta[b]): row(a, b) for a, b in product(V, repeat=2)}
    e = row(a0, b0)
    assert all(mu[e, x] == mu[x, e] == x for x in V)
    assert all(mu[x, y] for x, y in product(V[1:], repeat=2))
    t = next((y for y in V if any(mu[x, y] != mu[y, x] for x in V)), None)
    if t is None:
        F = [mu[x, x] ^ x for x in V]
    else:
        F = [mu[x, t] ^ mu[t, x] for x in V]
    assert all(F[x ^ y] == F[x] ^ F[y] for x, y in product(V, repeat=2))
    kernel = tuple(a for a in V if F[alpha[a]] == 0)
    assert kernel == (0, a0)
    return kernel


def walk(T, spaces, depth, counts):
    """Keep distinct reduction choices even if the child spaces coincide."""
    counts["nodes"] += 1
    counts["max_depth"] = max(counts["max_depth"], depth)
    support = [x for x in product(*spaces) if T[x]]
    assert support
    radicals = [set(spaces[i]) - {x[i] for x in support} for i in range(3)]
    reduced = False
    for i, j, k in permutations(range(3)):
        for c in spaces[k]:
            # Projecting the support at x[k]=c onto x[i] removes precisely
            # those vectors outside the left kernel of the contraction.
            active = {x[i] for x in support if x[k] == c}
            kernel = tuple(a for a in spaces[i] if a not in active)
            assert radicals[i] <= set(kernel)
            if active and len(kernel) > len(radicals[i]):
                reduced = True
                child = list(spaces)
                child[i] = kernel
                walk(T, child, depth + 1, counts)
    if reduced:
        return

    orders = {len(s) // len(r) for s, r in zip(spaces, radicals)}
    if orders == {2}:
        # Check the bit tensor on every representative of each coset.
        for x in product(*spaces):
            assert T[x] == int(all(x[i] not in radicals[i] for i in range(3)))
        counts["leaves"] += 1
        return

    assert orders == {4} and tuple(spaces) == (V, V, V)
    counts["product_nodes"] += 1
    for a0, b0 in product(V[1:], repeat=2):
        K = product_kernel(T, a0, b0)
        walk(T, (K, V, V), depth + 1, counts)


def check_tensors():
    counts = Counter()
    for mask in range(1, 256):
        walk(tensor(mask), (V, V, V), 0, counts)
        counts["forms"] += 1
    print("Tensor recursion:", " ".join(f"{k}={counts[k]}" for k in
          ("forms", "nodes", "leaves", "product_nodes", "max_depth")))
    assert counts == dict(forms=255, nodes=2955, leaves=2619,
                          product_nodes=12, max_depth=2)


def weight(x):
    return bin(x).count("1")


def dot(x, y):
    return weight(x & y) % 2


def amplitude(coset, x, z, y, fourier):
    """Integer numerator of <y|H^(optional) X(x) Z(z)|coset>.

    Drop the common coset normalization and, for Fourier readout, 2^(-7/2).
    XZ represents Y up to a scalar phase independent of the logical label.
    """
    total = 0
    for v in coset:
        if fourier or v ^ x == y:
            sign = dot(z, v) ^ (dot(y, v ^ x) if fourier else 0)
            total += (-1)**sign
    return total


def check_readout():
    # The Steane code uses the binary simplex code for both stabilizer rows.
    simplex = tuple(sum(dot(i, j + 1) << j for j in range(7)) for i in range(8))
    cosets = (simplex, tuple(v ^ 127 for v in simplex))
    words = {v: b for b, coset in enumerate(cosets) for v in coset}
    assert len(words) == 16
    assert all(dot(v, s) == 0 for v, s in product(words, simplex))
    errors = [(0, 0)]
    for j in range(7):
        bit = 1 << j
        errors.extend(((bit, 0), (0, bit), (bit, bit)))
    assert len(errors) == 22
    records = paths = pairs = 0
    for fourier, y in product((False, True), range(128)):
        nearest = [words[v] for v in words if weight(v ^ y) <= 1]
        assert len(nearest) == 1
        label = nearest[0]
        bra = (1, (-1)**label) if fourier else (1 - label, label)
        rows = []
        for x, z in errors:
            row = tuple(amplitude(c, x, z, y, fourier) for c in cosets)
            if row != (0, 0):
                assert row[0]*bra[1] == row[1]*bra[0]
                rows.append(row)
        assert rows
        records += 1
        paths += len(rows)
        for left, right in product(rows, repeat=2):
            assert left[0]*right[1] == left[1]*right[0]
            pairs += 1
    print(f"Steane readout: records={records} nonzero_paths={paths} "
          f"ordered_pairs={pairs}")
    assert (records, paths, pairs) == (256, 704, 2944)


if __name__ == "__main__":
    check_tensors()
    check_readout()
    print("All checks passed.")
