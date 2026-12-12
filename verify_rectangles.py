"""Certificate for two period-three boundary points, using rational rectangles."""

from fractions import Fraction as Q
from itertools import product

ZERO = (0, 0, 0)
ONE = (1, 0, 0)
INV = (-1, -1, 1)
# Child to (parent, digit), with letters numbered 1, 2, 3.
EDGES = {
    1: ((1, ZERO), (2, ZERO), (2, INV), (3, ZERO)),
    2: ((1, ONE),),
    3: ((2, ONE), (2, ZERO)),
}
# Rectangle order: lower and upper real part, lower and upper imaginary part.
BOXES = {
    1: tuple(Q(x) for x in ("-1.90", "1.45", "-1.15", "1.75")),
    2: tuple(Q(x) for x in ("0.10", "2.45", "-1.15", "1.15")),
    3: tuple(Q(x) for x in ("-1.10", "1.60", "-0.05", "1.75")),
}
N = 24
EPS = Q(1, 5)

def p(x):
    return x**3 - x**2 - x - 1


def interval_add(x, y):
    return x[0] + y[0], x[1] + y[1]


def interval_mul(x, y):
    vals = [a*b for a, b in product(x, y)]
    return min(vals), max(vals)


def interval_neg(x):
    return -x[1], -x[0]


def add(x, y):
    return interval_add(x[0], y[0]), interval_add(x[1], y[1])


def mul(x, y):
    real = interval_add(interval_mul(x[0], y[0]), interval_neg(interval_mul(x[1], y[1])))
    imag = interval_add(interval_mul(x[0], y[1]), interval_mul(x[1], y[0]))
    return real, imag


def interval_point(x):
    return x, x


def scale(box, x):
    return tuple(interval_mul(interval_point(x), axis) for axis in box)


def mul_alpha(coeffs):
    a, b, c = coeffs
    return c, a+c, b+c


def div_alpha(coeffs):
    a, b, c = coeffs
    return b-a, c-a, a


def combine(a, b, sign=1):
    return tuple(x+sign*y for x, y in zip(a, b))


def emb(coeffs, powers):
    z = ((Q(0), Q(0)), (Q(0), Q(0)))
    for c, power in zip(coeffs, powers):
        z = add(z, scale(power, c))
    return z


def root_box():
    lo, hi = Q("1.839286755214"), Q("1.839286755215")
    assert Q(16, 9) < lo < hi < Q(9, 4)
    assert p(lo) < 0 < p(hi)
    x = (1-hi)/2, (1-lo)/2
    x_squared = interval_mul(x, x)
    y2 = interval_add((1/hi, 1/lo), interval_neg(x_squared))
    y = Q("0.606290729206"), Q("0.606290729209")
    assert 0 < y[0]**2 < y2[0] <= y2[1] < y[1]**2
    return x, y


def prefix_bounds(alpha_box):
    one = ((Q(1), Q(1)), (Q(0), Q(0)))
    zero = ((Q(0), Q(0)), (Q(0), Q(0)))
    powers = [one, alpha_box, mul(alpha_box, alpha_box)]
    digit_boxes = {d: emb(d, powers) for d in (ZERO, ONE, INV)}
    weights = []
    alpha_power = one
    for _ in range(N):
        weights.append({d: mul(alpha_power, box) for d, box in digit_boxes.items()})
        alpha_power = mul(alpha_power, alpha_box)

    boxes = dict.fromkeys(EDGES, zero)
    for weight in reversed(weights):
        new_boxes = {}
        for a, edges in EDGES.items():
            candidates = [add(weight[d], boxes[b]) for b, d in edges]
            new_boxes[a] = tuple((min(z[j][0] for z in candidates),
                                  max(z[j][1] for z in candidates)) for j in (0, 1))
        boxes = new_boxes
    tail = 6 * Q(3, 4)**N
    for a, ((x0, x1), (y0, y1)) in boxes.items():
        X0, X1, Y0, Y1 = BOXES[a]
        assert X0 <= x0-tail <= x1+tail <= X1
        assert Y0 <= y0-tail <= y1+tail <= Y1
    return powers


def may_be_inside(a, residual, padding, powers):
    X0, X1, Y0, Y1 = BOXES[a]
    (x0, x1), (y0, y1) = emb(residual, powers)
    return not (x1 < X0-padding or x0 > X1+padding
                or y1 < Y0-padding or y0 > Y1+padding)


def next_offsets(states, digit, tail, powers):
    candidates = set()
    for a, offset in states:
        for b, d in EDGES[a]:
            t = div_alpha(combine(combine(offset, digit), d, -1))
            if may_be_inside(b, combine(tail, t), EPS, powers):
                candidates.add((b, t))
    return candidates


def next_residuals(residuals, powers):
    candidates = set()
    for a, w in residuals:
        for b, d in EDGES[a]:
            t = div_alpha(combine(w, d, -1))
            if may_be_inside(b, t, Q(0), powers):
                candidates.add((b, t))
    return candidates


def verify_period(name, digits, tails, expected, expected_refinement, powers):
    states = {(a, ZERO) for a in EDGES}
    # The tails determine a valid period because the affine recurrence holds.
    for j in range(3):
        assert tails[j] == combine(digits[j], mul_alpha(tails[(j+1) % 3]))
    for j, letters in enumerate(expected):
        states = next_offsets(states, digits[j % 3], tails[(j+1) % 3], powers)
        assert states == {(a, ZERO) for a in letters}
        print(f"{name} depth {j+1}: states {letters}, all offsets zero")
    assert expected[0] == expected[-1] and len(expected) == 4
    residual = combine(tails[1], (EPS, 0, 0), -1)
    remaining = {(a, residual) for a in expected[0]
                 if may_be_inside(a, residual, Q(0), powers)}
    sizes = [len(remaining)]
    for _ in range(len(expected_refinement)-1):
        remaining = next_residuals(remaining, powers)
        sizes.append(len(remaining))
    assert sizes == expected_refinement and not remaining
    print(f"{name} perturbation survivors: {sizes}")


def main():
    powers = prefix_bounds(root_box())
    print(f"Rational rectangle bounds verified at truncation depth {N}. Seed: none.")
    A = (Q(-1, 2), Q(-1), Q(1, 2))
    B = div_alpha(A)
    C = div_alpha(B)
    verify_period("13", (ZERO, ZERO, ONE), (A, B, C),
                  ((1, 3), (1, 2, 3), (1,), (1, 3)), [2, 1, 0], powers)
    D = (-2, -1, 1)
    E = (1, 1, -1)
    F = (1, -1, 0)
    verify_period("31", (INV, ONE, ZERO), (D, E, F),
                  ((2,), (1,), (1,), (2,)), [1, 0], powers)


if __name__ == "__main__":
    main()
