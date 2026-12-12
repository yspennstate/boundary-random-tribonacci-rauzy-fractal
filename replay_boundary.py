"""Replay the Tribonacci boundary graph using integer intervals."""
import argparse
from collections import Counter, deque
from fractions import Fraction
from functools import lru_cache
import os
import resource

SCALE = 10**30
DEN = 10**15
LAMBDA_LO = 1839286755214161
LAMBDA_HI = 1839286755214162
LAMBDA = (Fraction(LAMBDA_LO, DEN), Fraction(LAMBDA_HI, DEN))
POWERS = ((SCALE, SCALE), (LAMBDA_LO * DEN, LAMBDA_HI * DEN),
          (LAMBDA_LO**2, LAMBDA_HI**2))
DIRECTIONS = ((1, 0), (0, 1), (1, 1), (1, -1), (1, 2), (1, -2), (2, 1), (2, -1))
ZERO = (0, 0, 0)
DETERMINISTIC = (("12",), ("13",), ("1",))
RANDOM = (("12",), ("13", "31"), ("1",))
P = (1, 0, 0, -5, 0, -1, 8, 0, 2, -5, 0, -1, 1)
PRINTED_GRAPH = (
    (3,), (4, 5), (6,), (7, 2), (8,), (9,), (10,), (12, 13), (1, 2),
    (0,), (7, 2), (14, 2), (8,), (15,), (16, 17), (18, 19), (20, 13),
    (21,), (12, 13), (11,), (22, 2), (23, 19), (24, 25), (16, 17),
    (26, 5), (27,), (22, 2), (28, 0), (7, 2),
)


def multiply_m(v):
    a, b, c = v
    return (a+b+c, a, b)


def child_offset(v, h, d):
    a, b, c = (x+y-z for x, y, z in zip(v, h, d))
    return (b, c, a-b-c)


def prefix_edges(rule):
    edges = [[] for _ in rule]
    for parent, words in enumerate(rule):
        for word in words:
            prefix = [0, 0, 0]
            for letter in word:
                child = int(letter)-1
                edges[child].append((parent, tuple(prefix)))
                prefix[child] += 1
    return edges


def form_interval(v, direction):
    a, b, c = v
    u, w = direction
    coefficients = (2*u*a+(2*w-u)*b, -u*b+(u-2*w)*c, -u*c)
    lo = hi = 0
    for coefficient, (power_lo, power_hi) in zip(coefficients, POWERS):
        endpoints = (coefficient*power_lo, coefficient*power_hi)
        lo += min(endpoints)
        hi += max(endpoints)
    return lo, hi


def support_intervals(edges, depth, directions):
    shifted = []
    powers = {p: p for row in edges for _, p in row}
    for _ in range(depth):
        shifted.append(powers)
        powers = {digit: multiply_m(v) for digit, v in powers.items()}
    supports = []
    for u, w in directions:
        intervals = [(0, 0)]*3
        for digit_vectors in reversed(shifted):
            digit_bounds = {p: form_interval(v, (u, w)) for p, v in digit_vectors.items()}
            next_intervals = []
            for row in edges:
                lo = min(digit_bounds[p][0] + intervals[b][0] for b, p in row)
                hi = max(digit_bounds[p][1] + intervals[b][1] for b, p in row)
                next_intervals.append((lo, hi))
            intervals = next_intervals
        denominator = 4**depth
        numerator = SCALE * 12 * (abs(u) + 2*abs(w)) * 3**depth
        tail = (numerator + denominator - 1)//denominator
        supports.append([(lo-tail, hi+tail) for lo, hi in intervals])
    return supports


def reachable(seeds, graph):
    seen = set(seeds)
    pending = list(seen)
    while pending:
        for successor in graph[pending.pop()]:
            if successor not in seen:
                seen.add(successor)
                pending.append(successor)
    return seen


def transpose(graph):
    result = {vertex: [] for vertex in graph}
    for vertex, outgoing in graph.items():
        for successor in outgoing:
            result[successor].append(vertex)
    return result


def enumerate_graph(depth, directions, root_bound):
    deterministic = prefix_edges(DETERMINISTIC)
    random = prefix_edges(RANDOM)
    det_support = support_intervals(deterministic, depth, directions)
    rand_support = support_intervals(random, depth, directions)
    differences = {
        (a, b): [
            (t[a][0]-k[b][1], t[a][1]-k[b][0])
            for t, k in zip(det_support, rand_support)
        ]
        for a in range(3) for b in range(3)
    }

    @lru_cache(maxsize=32768)
    def projection(v, index):
        return form_interval(v, directions[index])

    def admissible(a, b, v):
        for index, (lo, hi) in enumerate(differences[a, b]):
            value_lo, value_hi = projection(v, index)
            if value_lo > hi or value_hi < lo:
                return False
        return max(map(abs, v)) <= 2000

    roots = set()
    nonempty_root_copies = 0
    for m in range(-root_bound, root_bound+1):
        for n in range(-root_bound, root_bound+1):
            v = (m, n, -m-n)
            for a in range(3):
                pairs = frozenset((b, v) for b in range(3) if admissible(a, b, v))
                if pairs:
                    roots.add((a, pairs))
                    nonempty_root_copies += 1
    pending = deque(sorted(roots, key=lambda state: (state[0], sorted(state[1]))))
    seen = set(roots)
    graph = {}
    while pending:
        state = a, pairs = pending.popleft()
        outgoing = []
        for c, d in deterministic[a]:
            new_pairs = set()
            for b, v in pairs:
                for e, h in random[b]:
                    offset = child_offset(v, h, d)
                    if admissible(c, e, offset):
                        new_pairs.add((e, offset))
            child = (c, frozenset(new_pairs))
            outgoing.append(child)
            if child not in seen:
                seen.add(child)
                pending.append(child)
        graph[state] = outgoing

    marked = reachable((state for state in graph if not state[1]), transpose(graph))
    mixed = {state for state in marked if state[1]}
    induced = {state: [child for child in graph[state] if child in mixed] for state in mixed}
    retained = reachable(roots & mixed, induced)
    kept = {state: [child for child in induced[state] if child in retained] for state in retained}

    reverse = transpose(kept)
    unassigned = set(kept)
    cyclic = []
    while unassigned:
        vertex = next(iter(unassigned))
        component = reachable([vertex], kept) & reachable([vertex], reverse)
        unassigned.difference_update(component)
        if len(component) > 1 or vertex in kept[vertex]:
            cyclic.append(component)

    counts = (len(roots), len(graph), len(graph)-len(marked), len(retained), len(cyclic))
    print("root candidates:", 3*(2*root_bound+1)**2, "nonempty root copies:", nonempty_root_copies)
    print("distinct roots, reachable, no empty descendant, retained, cyclic SCCs:", counts)
    print("reachable empty states:", sum(not state[1] for state in graph))
    print("largest reachable admissible coordinate:", max(
        abs(x) for _, pairs in graph for _, v in pairs for x in v))
    assert len(cyclic) == 1
    ordered = sorted(cyclic[0], key=lambda state: (state[0], sorted(state[1])))
    indices = {state: i for i, state in enumerate(ordered)}
    adjacency = tuple(tuple(indices[child] for child in kept[state] if child in indices)
                      for state in ordered)
    print("cyclic SCC size and internal edges:", len(adjacency), sum(map(len, adjacency)))
    return counts, adjacency


def iso_mapping(source, target):
    # Refine both graphs together using incoming and outgoing neighbor colors.
    size = len(source)
    assert size == len(target)
    combined = {i: list(row) for i, row in enumerate(source)}
    combined.update({i+size: [j+size for j in row] for i, row in enumerate(target)})
    inverse = transpose(combined)
    colors = [0]*(2*size)
    while True:
        signatures = [
            (colors[i], tuple(sorted(colors[j] for j in combined[i])),
             tuple(sorted(colors[j] for j in inverse[i])))
            for i in range(2*size)
        ]
        partition = {signature: c for c, signature in enumerate(sorted(set(signatures)))}
        refined = [partition[signature] for signature in signatures]
        if len(set(refined)) == len(set(colors)):
            colors = refined
            break
        colors = refined

    rows = [Counter(row) for row in source]
    target_rows = [Counter(row) for row in target]
    candidates = [[j for j in range(size) if colors[i] == colors[j+size]]
                  for i in range(size)]
    order = sorted(range(size), key=lambda i: len(candidates[i]))

    def extend(mapping, used):
        if len(mapping) == size:
            return mapping.copy()
        i = order[len(mapping)]
        for j in candidates[i]:
            if j in used or rows[i][i] != target_rows[j][j]:
                continue
            if any(rows[i][k] != target_rows[j][l] or rows[k][i] != target_rows[l][j]
                   for k, l in mapping.items()):
                continue
            mapping[i] = j
            result = extend(mapping, used | {j})
            if result is not None:
                return result
            del mapping[i]
        return None

    result = extend({}, set())
    assert result is not None
    assert all(Counter(result[j] for j in source[i]) == target_rows[result[i]]
               for i in range(size))
    return tuple(result[i] for i in range(size))


def charpoly(adjacency):
    size = len(adjacency)
    power = [[int(i == j) for j in range(size)] for i in range(size)]
    traces = [0]
    for _ in range(size):
        power = [[sum(power[k][j] for k in adjacency[i]) for j in range(size)]
                 for i in range(size)]
        traces.append(sum(power[i][i] for i in range(size)))
    coefficients = [1]
    for k in range(1, size+1):
        total = -sum(coefficients[k-i]*traces[i] for i in range(1, k+1))
        quotient, remainder = divmod(total, k)
        assert remainder == 0
        coefficients.append(quotient)
    return tuple(coefficients)


def determinant_at(adjacency, x):
    """Evaluate det(xI-B) using fraction-free elimination with row pivoting."""
    size = len(adjacency)
    matrix = [[x*int(i == j) for j in range(size)] for i in range(size)]
    for i, row in enumerate(adjacency):
        for j in row:
            matrix[i][j] -= 1
    sign = divisor = 1
    for k in range(size-1):
        pivot_row = next((i for i in range(k, size) if matrix[i][k]), None)
        if pivot_row is None:
            return 0
        if pivot_row != k:
            matrix[k], matrix[pivot_row] = matrix[pivot_row], matrix[k]
            sign = -sign
        pivot = matrix[k][k]
        for i in range(k+1, size):
            for j in range(k+1, size):
                numerator = pivot*matrix[i][j] - matrix[i][k]*matrix[k][j]
                matrix[i][j], remainder = divmod(numerator, divisor)
                assert remainder == 0
            matrix[i][k] = 0
        divisor = pivot
    return sign*matrix[-1][-1]


def horner(poly, x):
    value = 0
    for coefficient in poly:
        value = value*x + coefficient
    return value


def perron_bracket(adjacency, power):
    vector = [1]*len(adjacency)
    for _ in range(power):
        vector = [sum(vector[j] for j in row) for row in adjacency]
    assert min(vector) > 0
    ratios = [Fraction(sum(vector[j] for j in row), vector[i])
              for i, row in enumerate(adjacency)]
    return min(ratios), max(ratios)


def log_bound(x, terms=40):
    t = (x-1)/(x+1)
    assert 0 < t < 1
    total = 2*sum(t**(2*k+1)/(2*k+1) for k in range(terms))
    tail = 2*t**(2*terms+1)/((2*terms+1)*(1-t*t))
    return total, total+tail


def decimal_enclosure(lo, hi, places):
    scale = 10**places
    floor = lo*scale//1
    ceil = -((-hi*scale)//1)
    return floor, ceil, scale


def check_endpoints():
    lo, hi = LAMBDA
    cubic = (1, -1, -1, -1)
    assert horner(cubic, lo) < 0 < horner(cubic, hi)
    assert lo > Fraction(16, 9) and hi < Fraction(49, 25)
    assert 1/hi-(hi-1)**2/4 > Fraction(1, 4)
    assert form_interval(ZERO, (1, 1)) == (0, 0)
    for d in [(0, 0, 0), (1, 0, 0), (0, 0, 1)]:
        for h in [(0, 0, 0), (1, 0, 0), (0, 0, 1)]:
            for v in [(0, 0, 0), (100, 100, -200), (-100, -100, 200)]:
                assert multiply_m(child_offset(v, h, d)) == tuple(
                    x+y-z for x, y, z in zip(v, h, d))
    for rule in (DETERMINISTIC, RANDOM):
        edges = prefix_edges(rule)
        zero = support_intervals(edges, 0, ((1, 0), (0, 1)))
        assert zero == [[(-12*SCALE, 12*SCALE)]*3, [(-24*SCALE, 24*SCALE)]*3]
        one = support_intervals(edges, 1, ((1, 0),))
        first_digits = [form_interval(p, (1, 0)) for _, p in edges[0]]
        assert one[0][0] == (min(lo for lo, _ in first_digits)-9*SCALE,
                             max(hi for _, hi in first_digits)+9*SCALE)
    assert determinant_at(((0,),), 1) == 0
    assert determinant_at(((1,), (0,)), 0) == -1
    assert determinant_at(((1, 1), (0,)), 3) == 7
    print("cubic enclosure, geometric inequalities, zero/one-depth cases, offset inversion: passed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--depth", type=int, default=28)
    parser.add_argument("--axes-only", action="store_true")
    parser.add_argument("--root-bound", type=int, default=100)
    args = parser.parse_args()
    directions = DIRECTIONS[:2] if args.axes_only else DIRECTIONS
    available = os.sysconf("SC_AVPHYS_PAGES")*os.sysconf("SC_PAGE_SIZE")
    estimated_cap = 128*1024**2
    assert estimated_cap < available//2
    print("memory estimate bytes:", estimated_cap, "system available bytes:", available)
    print("seed: none (exact deterministic replay)")
    print("support depth:", args.depth, "directions:", directions,
          "root box:", args.root_bound, "offset box:", 2000)
    check_endpoints()
    counts, adjacency = enumerate_graph(args.depth, directions, args.root_bound)
    if (args.depth, args.axes_only, args.root_bound) == (28, False, 100):
        assert counts == (14, 112, 67, 42, 1)
    if len(adjacency) == len(PRINTED_GRAPH) and charpoly(adjacency) == P+(0,)*17:
        print("isomorphism to printed ordering:", iso_mapping(adjacency, PRINTED_GRAPH))
    else:
        print("cyclic adjacency differs from printed certificate")
        if (args.depth, args.axes_only, args.root_bound) == (28, False, 100):
            raise AssertionError("baseline cyclic adjacency differs")

    coefficients = charpoly(adjacency)
    print("characteristic coefficients:", coefficients)
    evaluation_points = range(-len(adjacency)//2, -len(adjacency)//2+len(adjacency)+1)
    for x in evaluation_points:
        assert determinant_at(adjacency, x) == horner(coefficients, x)
    print("fraction-free determinant agrees at", len(evaluation_points), "distinct integers")
    rho_lo, rho_hi = perron_bracket(adjacency, 1200)
    print("Perron rational enclosure (lower numerator, upper numerator, denominator):",
          decimal_enclosure(rho_lo, rho_hi, 12))
    if coefficients == P+(0,)*17:
        printed_lo = Fraction(1465571231876, 10**12)
        printed_hi = Fraction(1465571231877, 10**12)
        assert printed_lo <= rho_lo <= rho_hi <= printed_hi
        assert horner(P, printed_lo) < 0 < horner(P, printed_hi)
    dimension_lo = 2*log_bound(rho_lo)[0]/log_bound(LAMBDA[1])[1]
    dimension_hi = 2*log_bound(rho_hi)[1]/log_bound(LAMBDA[0])[0]
    print("dimension rational enclosure (lower numerator, upper numerator, denominator):",
          decimal_enclosure(dimension_lo, dimension_hi, 15))
    assert Fraction(125454207895, 10**11) < dimension_lo
    assert dimension_hi < Fraction(125454207905, 10**11)
    print("peak RSS KiB:", resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__ == "__main__":
    main()
