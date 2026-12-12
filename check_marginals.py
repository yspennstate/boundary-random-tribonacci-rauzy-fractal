#!/usr/bin/env python3
"""Checks for the boundary-contact theorem for the random substitution 1 -> 12, 2 -> 13 or 31, 3 -> 1.

In the complex coordinate L = (1, alpha-1, 1/alpha) a subtile R_a is the set of sums sum_j alpha^j d_j along infinite
paths from a in the digit graph below. The script
  1. approximates every R_a by all path sums of a fixed depth and checks that they lie in the rectangles B_a;
  2. checks that p13 = alpha^2/(1-alpha^3) and p31 = 1/alpha - 1 are path sums of the two marginals;
  3. repeats the exterior search of the proof in exact arithmetic in Q(alpha) (triples (a,b,c) = a+b*alpha+c*alpha^2),
     with the rectangle tests done in floating point with a margin, and reports the retained states at each depth;
  4. reports the distance from q_n = z_0 - alpha^n/5 to the approximated R_theta, which must stay positive and shrink.
Python 3, standard library."""

from fractions import Fraction as Fr
import cmath

# real root of x^3 - x^2 - x - 1, then the complex root with positive imaginary part
lam = 1.839286755214161
for _ in range(60):
    lam -= (lam ** 3 - lam ** 2 - lam - 1) / (3 * lam ** 2 - 2 * lam - 1)
x = (1 - lam) / 2
y = (1 / lam - x * x) ** 0.5
al = complex(x, y)
assert abs(al ** 3 - al ** 2 - al - 1) < 1e-12

# digits as triples in Q(alpha); 1/alpha = alpha^2 - alpha - 1
ZERO, ONE, AINV = (Fr(0), Fr(0), Fr(0)), (Fr(1), Fr(0), Fr(0)), (Fr(-1), Fr(-1), Fr(1))
# edges child -> parent: (child, parent, digit, marginal)
EDGES = [(1, 1, ZERO, "both"), (2, 1, ONE, "both"), (1, 2, ZERO, "13"), (3, 2, ONE, "13"),
         (3, 2, ZERO, "31"), (1, 2, AINV, "31"), (1, 3, ZERO, "both")]
B = {1: (-1.90, 1.45, -1.15, 1.75), 2: (0.10, 2.45, -1.15, 1.15), 3: (-1.10, 1.60, -0.05, 1.75)}


def ev(t):
    return complex(float(t[0])) + float(t[1]) * al + float(t[2]) * al * al


def sub(u, v):
    return tuple(a - b for a, b in zip(u, v))


def add(u, v):
    return tuple(a + b for a, b in zip(u, v))


def div_alpha(t):
    a, b, c = t
    return (b - a, c - a, a)


def out_edges(state, which):
    return [(p, d) for (c, p, d, m) in EDGES if c == state and (which == "random" or m in ("both", which))]


def path_sums(state, depth, which):
    """All sums sum_{j<depth} alpha^j d_j along paths of length depth from state (rounded to dedupe)."""
    cur = {(state, 0j)}
    pw = 1 + 0j
    for _ in range(depth):
        nxt = set()
        for (s, z) in cur:
            for (p, d) in out_edges(s, which):
                w = z + pw * ev(d)
                nxt.add((p, complex(round(w.real, 12), round(w.imag, 12))))
        cur = nxt
        pw *= al
    return [z for (_, z) in cur]


def main():
    print(f"alpha = {al.real:.12f} + {al.imag:.12f} i, |alpha| = {abs(al):.12f}")
    depth = 18
    tail = 6 * abs(al) ** depth / (1 - abs(al))
    pts = {}
    for a in (1, 2, 3):
        P = path_sums(a, depth, "random")
        pts[a] = P
        r0, r1, i0, i1 = B[a]
        worst = min(min(z.real - r0, r1 - z.real, z.imag - i0, i1 - z.imag) for z in P)
        print(f"R_{a}: {len(P)} path sums at depth {depth}; least margin to B_{a}: {worst:.4f} (tail bound {tail:.2e})")
    p13 = al ** 2 / (1 - al ** 3)
    p31 = 1 / al - 1
    for name, z, cyc in (("p13", p13, [ZERO, ZERO, ONE]), ("p31", p31, [AINV, ONE, ZERO])):
        s = sum(al ** j * ev(cyc[j % 3]) for j in range(300))
        print(f"{name} = {z.real:.12f} + {z.imag:.12f} i; periodic digit sum differs by {abs(s - z):.1e}")
    allpts = pts[1] + pts[2] + pts[3]
    dmax = max(abs(ev(d)) for (_, _, d, _) in EDGES)
    tailR = dmax * abs(al) ** depth / (1 - abs(al))
    print(f"every point of R_theta is within {tailR:.3e} of a depth-{depth} path sum")
    eps = Fr(1, 5)
    for name, cyc in (("13", [ZERO, ZERO, ONE]), ("31", [AINV, ONE, ZERO])):
        z = [None] * 3
        for j in range(3):
            # z_j = sum_i alpha^i e_{j+i} = (e_j + alpha e_{j+1} + alpha^2 e_{j+2}) / (1 - alpha^3), as a float
            z[j] = sum(al ** i * ev(cyc[(j + i) % 3]) for i in range(3)) / (1 - al ** 3)
        # exterior search with exact offsets
        cand = {(a, ZERO) for a in (1, 2, 3)}
        rows = []
        for j in range(5):
            rows.append(sorted({a for (a, _) in cand}))
            nxt = set()
            for (a, t) in cand:
                for (p, d) in out_edges(a, "random"):
                    t2 = div_alpha(add(sub(t, d), cyc[j % 3]))
                    w = z[(j + 1) % 3] + ev(t2)
                    r0, r1, i0, i1 = B[p]
                    e = float(eps) + 1e-9
                    if r0 - e <= w.real <= r1 + e and i0 - e <= w.imag <= i1 + e:
                        nxt.add((p, t2))
            cand = nxt
        offs = {t for (_, t) in cand}
        print(f"marginal {name}: retained states at depths 0..4: {rows}; offsets at depth 5 all zero: {offs <= {ZERO}}")
        for n in (1, 4, 7, 10):
            q = z[0] - float(eps) * al ** n
            d = min(abs(q - w) for w in allpts)
            dec = 'decisive' if d > tailR else 'within the approximation error, not decisive'
            print(f"  q_{n}: |q - z_0| = {abs(q - z[0]):.3e}, distance to approximated R_theta = {d:.3e} ({dec})")
    print("done")


if __name__ == "__main__":
    main()
