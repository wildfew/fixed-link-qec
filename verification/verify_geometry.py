"""Finite checks of the spacetime cuts in Appendices F and G. Python 3.10+."""
from itertools import combinations, product
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def sweeps(regions):
    # T=3, local path p=1, shortcut allowance s=1. A saturated choice
    # b=2h leaves capacities h,0,h. Leave one wire outside the regions.
    assert regions == 4
    h = 6
    cells = [list(range(2*h*i,2*h*(i+1))) for i in range(regions)]
    # The extra uncolored wire is between the first two regions.
    for i in range(1, regions):
        cells[i] = [v+1 for v in cells[i]]
    n = 2*h*regions+1
    labels = [0]*n
    final = [0]*n
    for i,cell in enumerate(cells):
        for j,v in enumerate(cell if i%2 == 0 else reversed(cell)):
            if j < h:
                labels[v] = i+1
            final[v] = i+1
    # Layers 2 and 3 have the same boundaries. Select any subset of the
    # crossing local edges. Permit one shortcut between fixed interior
    # representatives of any two runs, or no shortcut.
    edges = [(i,i+1) for i in range(n-1) if labels[i] != labels[i+1]]
    assert len(edges) == h-1
    ends = [0]+[v for _,v in edges]+[n]
    reps = [(a+b)//2 for a,b in zip(ends,ends[1:])]
    assert min(b-a for a,b in zip(ends,ends[1:])) >= 3
    active = sorted(set(reps).union(*edges))
    layers = []
    for mask in product(range(2), repeat=len(edges)):
        chosen = [e for flag,e in zip(mask,edges) if flag]
        for shortcut in [None,*combinations(reps,2)]:
            gates = chosen + ([shortcut] if shortcut else [])
            assert len(set().union(*gates)) == 2*len(gates)
            mismatch = {u for u,v in gates if labels[u] != labels[v]}
            assert len(mismatch) <= h
            layers.append((gates,mismatch))
    # Delete all physical links swept at slots 1 and 3. All quiet wires
    # outside 'active' are independent identity paths. Independently test
    # the resulting undirected tensor network for connections between
    # different terminal colors. Label zero includes the input boundary.
    # The two gates incident at a mismatch must be insulated on BOTH sides.
    j1 = {v for v in active if labels[v]}
    j3 = {v for v in active if final[v] != labels[v]}

    def crosses(gates, first, middle, last):
        # Each entry describes the disjoint-set parent of a layer-wire
        # index, with its pin to an input or output terminal installed.
        parents = list(range(2*n+regions+1))
        for u in active:
            if u not in first and u not in j1:
                parents[u] = 2*n
            if u not in last and u not in j3:
                parents[u+n] = 2*n+final[u]

        def root(j):
            while parents[j] != j:
                j = parents[j]
            return j

        for u,v in gates:
            a,b = root(u),root(v)
            if a != b:
                if a >= 2*n and b >= 2*n:
                    return True
                parents[min(a,b)] = max(a,b)
        for u in active:
            if u in middle:
                continue
            a,b = root(u),root(u+n)
            if a != b:
                if a >= 2*n and b >= 2*n:
                    return True
                parents[min(a,b)] = max(a,b)
        return False

    failures = [0,0,0]
    for (g2,l2),(g3,l3) in product(layers,repeat=2):
        gates = g2 + [(u+n,v+n) for u,v in g3]
        for i,guards in enumerate(((l2,l2|l3,l3), (l2,l3,set()), (set(),l2,l3))):
            failures[i] += crosses(gates,*guards)
    assert failures[0] == 0 and min(failures[1:]) > 0
    print(f"{regions} regions, {n} wires, {len(layers)**2} schedules: "
          f"boundary crossings with both, incoming only, outgoing only = {failures}")


def private_pairs():
    # On a seven-wire line, score the actual number of uncut links between
    # sides of the prefix assignment over all sequences of matchings. The
    # prefix attack never inspects the hidden endpoints. A max-plus recursion
    # retains exactly the layer's assignment mask, sufficient for scoring
    # the next set of links. This covers feedback-dependent schedules too.
    n = 7
    full = (1 << n)-1

    def matchings(vertices):
        if not vertices:
            yield ()
            return
        u, *rest = vertices
        for tail in matchings(rest):
            yield ((u,),)+tail
        for i,v in enumerate(rest):
            for tail in matchings(rest[:i]+rest[i+1:]):
                yield ((u,v),)+tail

    layers = list(matchings(list(range(n))))
    assert len(layers) == 232
    tested = weakened = 0
    for s in (0,1,2,3,9):
        allowed = [layer for layer in layers
                   if sum(g[-1]-g[0]>1 for g in layer) <= s]
        assignment = []
        for prefix in range(n+1):
            assignment.append({sum(1 << v for g in layer if g[-1] < prefix for v in g)
                               for layer in allowed})
        for b in range(1,n+1):
            for horizon in range(1,9):
                for k in range(1,n+1):
                    length = horizon if not s else min(horizon,(k+2*s-1)//(2*s))
                    assert length >= 1 and 2*s*(length-1) < k
                    scores = {0:0}
                    prefix = 0
                    for step in range(length):
                        after = min(n,prefix+b-int(step>0))
                        erased = ((1 << after)-(1 << prefix))
                        if 0 < prefix < n:
                            erased |= 1 << (prefix-1)
                        assert erased.bit_count() <= b
                        targets = {full} if step+1 == length else assignment[after]
                        scores = {new:max(score+((old ^ new) & ~erased).bit_count()
                                          for old,score in scores.items())
                                  for new in targets}
                        prefix = after
                    residual = max(0,n-length*b+(length-1))
                    actual = scores[full]
                    assert actual <= residual+2*s*(length-1)
                    if actual >= k:
                        assert length*b <= n-k+(length-1)*(1+2*s)
                    weakened += int(actual > residual+s*(length-1))
                    tested += 1
    assert weakened > 0
    print(f"Private pairs: {len(layers)} matchings, {tested} parameter choices, "
          f"{weakened} violations with half the shortcut link allowance")


def matchings(vertices):
    """All disjoint singles and pairs, including arbitrary-length pairs."""
    if not vertices:
        yield ()
        return
    x, *rest = vertices
    for m in matchings(rest):
        yield ((x,),) + m
    for i, y in enumerate(rest):
        for m in matchings(rest[:i] + rest[i + 1:]):
            yield ((x, y),) + m


def reachable(schedule, cuts):
    """Undirected tensor connectivity from the input after severing links."""
    n = sum(map(len, schedule[0]))
    graph = {}
    for t, layer in enumerate(schedule):
        for gate in layer:
            legs = [(s, v) for s in (2 * t, 2 * t + 1) for v in gate]
            for a in legs:
                graph.setdefault(a, set()).update(legs)
        for v in range(n):
            if v in cuts[t]:
                continue
            a, b = (2 * t + 1, v), (2 * t + 2, v)
            graph[a].add(b)
            graph.setdefault(b, set()).add(a)
    seen = set()
    queue = [(0, v) for v in range(n)]
    while queue:
        a = queue.pop()
        if a not in seen:
            seen.add(a)
            queue.extend(graph[a])
    return {v for t, v in seen if t == 2 * len(schedule)}


def test_one():
    tested = 0
    for n in range(2, 7):
        ordinary = [g for g in matchings(tuple(range(n)))
                    if all(max(pair) - min(pair) <= 1 for pair in g)]
        for b in range(2, min(4, n) + 1):
            partial = []
            for t in range(1, 4):
                old = 0 if t == 1 else min(n, b + (t - 2) * (b - 1))
                new = min(n, b + (t - 1) * (b - 1))
                erased = set(range(old, new))
                if 0 < old < n:
                    erased.add(old - 1)
                assert len(erased) <= b
                partial.append(erased)
                for schedule in product(ordinary, repeat=t):
                    assert reachable(schedule, partial) <= set(range(new, n))
                    tested += 1
    witness = [((0,), (1,), (2,)), ((0,), (1, 2))]
    assert reachable(witness, [{0, 1}, {1, 2}]) == set()
    assert reachable(witness, [{0, 1}, {2}]) == {1}
    print(f"F.1: {tested} nearest-neighbor schedules, n=2..6, T=1..3")
    print("Negative control: omitting the second boundary replacement leaves output 1 connected")


def test_branch():
    # Dense 2-qubit Kraus matrices, integer amplitudes with normalization omitted.
    # Three wires. Attack after tick 1 on 0,1 and after tick 2 on 1,2.
    # Enumerate rank-one replacements |0><z|, with a joint gate on 1,2 at tick 2.
    matrices = (
        ((1, 1, 1, 1), (1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1)),
        ((1, 2, 0, 1), (0, -1, 2, 3), (1, 1, 1, 0), (1, -1, 2, 4)),
    )
    count = 0
    for gate, a, b, c, d in product(matrices, *(range(2) for _ in range(4))):
        columns = []
        for x in range(8):
            # Tick 1 applies a Hadamard to each wire, then two replacements.
            vec = [(-1) ** ((x & j).bit_count()) if j % 4 == a + 2 * b else 0
                   for j in range(8)]
            after_reset = [vec[a + 2 * b + 4 * (j // 4)] if j % 4 == 0 else 0
                           for j in range(8)]
            # Tick 2 includes a simultaneous Hadamard on wire 0.
            result = []
            for i in range(8):
                value = 0
                if i < 2:
                    for j in range(8):
                        value += ((-1) ** (i * (j % 2)) *
                                  gate[c + 2 * d][j // 2] * after_reset[j])
                result.append(value)
            columns.append(result)
        for x, y in product(columns, repeat=2):
            assert x[0] * y[1] == x[1] * y[0]
        if any(any(col) for col in columns):
            count += 1
    assert count > 0
    print(f"F.1: rank at most one in all 32 integer examples, {count} nonzero branches")
    # A SWAP on 1,2 would carry the unswept input 2 directly to output 1
    # without the last guard. Project the lost qubits on zero in this example.
    surviving = [((x >> 2) << 1) for x in (0, 4)]
    assert surviving == [0, 2]


if __name__ == "__main__":
    sweeps(4)
    private_pairs()
    test_one()
    test_branch()
