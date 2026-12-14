"""Run with python3 -B check.py. Standard library only.

Exact tests for the Cayley sign and degree subroutines, then floating-point
checks of the temporal estimate and the physical repair tolerances. The small
orientation fixture does not attempt feasibility at a full guarded level.
"""
from functools import lru_cache
from itertools import combinations, permutations, product
from math import cos, dist, pi, sin, sqrt


BASIS = tuple(tuple(int(a == b) for a in range(4)) for b in range(4))
SIDE = 9
I = (5, 0, 0, 0)
X = (0, 5, 0, 0)


def dot(a, b):
    return sum(u*v for u, v in zip(a, b))


def multiply(q, r):
    a, b, c, d = q
    e, f, g, h = r
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def parity(order):
    return (-1)**sum(a > b for a, b in combinations(order, 2))


SIGNS = tuple((p, parity(p)) for p in permutations(range(4)))


@lru_cache(maxsize=None)
def det(columns):
    a, b, c, d = columns
    return sum(sign*a[i]*b[j]*c[k]*d[l] for (i, j, k, l), sign in SIGNS)


@lru_cache(maxsize=None)
def rank(columns):
    # Independent columns can always be completed using standard basis vectors.
    for size in range(len(columns), 0, -1):
        for chosen in combinations(columns, size):
            if any(det(chosen + more) for more in combinations(BASIS, 4-size)):
                return size
    return 0


def spin(x, y, orientation):
    """Equatorial ring about one south pole. All vectors are scaled by five."""
    a, b = orientation*(x-SIDE//2), y-SIDE//2
    if max(abs(a), abs(b)) == 1:
        return (0, 3*a, 4*b, 0) if a*b else (0, 5*a, 5*b, 0)
    return (0, 0, 0, -5 if a == b == 0 else 5)


def trajectory(x, y, orientation, active):
    # A step with scalar input 2 and vector input 2*n gives factors -i and n.
    scalar, path = (1, 0), [I]
    n = spin(x, y, orientation)
    for step in range(SIDE):
        if step < active:
            scalar = (scalar[1], -scalar[0])
            result = multiply(n, path[-1])
            assert all(v % 5 == 0 for v in result)
            path.append(tuple(v//5 for v in result))
        else:
            path.append(path[-1])
    assert scalar[1] == 0 and path[-1][0] == 5*scalar[0]
    sign = (5*scalar[0]+path[-1][0])//10
    assert sign in (-1, 1)
    return sign, path + [(5*sign, 0, 0, 0), X, I]


def integer_test(orientation, active):
    grid = {}
    signs = set()
    for x, y in product(range(SIDE), repeat=2):
        sign, grid[x, y] = trajectory(x, y, orientation, active)
        signs.add(sign)
    assert len(signs) == 1

    cells, faces = {}, set()
    for x, y, t in product(range(SIDE), range(SIDE), range(SIDE+3)):
        for order in permutations(range(3)):
            pos = [x, y, t]
            verts = [grid[x, y][t]]
            for axis in order:
                pos[axis] += 1
                verts.append(grid[pos[0] % SIDE, pos[1] % SIDE][pos[2]])
            key = tuple(verts)
            if key not in cells:
                # The sum separates this convex hull from zero.
                assert all(dot(a, b) >= 0 for a, b in combinations(verts, 2))
                faces.update(combinations(key, 3))
            cells[key] = cells.get(key, 0) + parity(order)

    ray = None
    for u in range(1, 3*len(faces)+2):
        test = (1, u, u*u, u**3)
        if all(rank(face+(test,)) > rank(face) for face in faces):
            ray = test
            break
    assert ray is not None
    degree = 0
    for columns, weight in cells.items():
        value = det(columns)
        if not value:
            continue
        if all(value*det(columns[:i]+(ray,)+columns[i+1:]) > 0 for i in range(4)):
            degree += weight*(1 if value > 0 else -1)
    return signs.pop(), -degree


def alternating_control():
    """Every time cell uses first X then Y. The cell mean is (X+Y)/2."""
    for count in (16, 64, 256):
        angle = 0.5/count
        exact_step = multiply((cos(angle), 0, sin(angle), 0),
                              (cos(angle), sin(angle), 0, 0))
        h = angle*angle/2
        computed_step = ((1-h)/(1+h), angle/(1+h), angle/(1+h), 0)
        exact = computed = (1, 0, 0, 0)
        worst = 0.
        for _ in range(count):
            exact = multiply(exact_step, exact)
            computed = multiply(computed_step, computed)
            worst = max(worst, dist(exact, computed))
        assert 0 < worst <= 1/count
        print(f"alternating cells {count:3d}    maximum error {worst:.9f}    bound {1/count:.9f}")


def guard():
    # Normalized parameters of the static degree-one example with gamma=pi.
    w, lip, sigma = 2*pi, 2*pi*pi, 1.
    for j in range(3, 1000):
        r = 1/(j*j)
        c = w*w*r
        b = c + lip*(1/j+r) + 6*w/j
        h = b + 2*lip*r + w*r
        if h < sigma*sigma/4:
            assert 2*sigma-c-b-lip*r > sigma
            print(f"first guarded j {j}    sample allowance {c+b:.9f}    "
                  f"singular-value loss {c+b+lip*r:.9f}")
            return
    raise AssertionError("guard search exhausted")


if __name__ == "__main__":
    for orientation, active, expected in [(1, 0, (1, 0)), (1, 2, (-1, 1)),
                                           (-1, 2, (-1, -1)), (1, 4, (1, 2))]:
        got = integer_test(orientation, active)
        assert got == expected, (got, expected)
        print(f"orientation {orientation:+d}    pulses {active}    p {got[0]:+d}    W {got[1]:+d}")
    alternating_control()
    guard()
