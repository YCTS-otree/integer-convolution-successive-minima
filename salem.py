"""Finite certificate for signed expansions at the real root alpha > 1 of
g(z) = z^4 - z^3 - z^2 - z + 1.

Run with Python 3.10 or later: python -I -S -B salem.py
Only the standard library is needed. All checks also run under -O.

This verifies the sector covers and the terminal enumeration. The paper
proves why these finite tests imply termination and the spectrum identity.
"""

from fractions import Fraction
from itertools import product
from math import isqrt


Q = 10**12
DIGITS = (-1, 0, 1)
ZERO = (0, 0)
ONE = (Q, Q)


def require(condition, message):
    if not condition:
        raise AssertionError(message)


# A pair (lo, hi) denotes the closed interval [lo/Q, hi/Q].
# Arithmetic rounds outwards, including when an endpoint is negative.
def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def neg(x):
    return -x[1], -x[0]


def scale(k, x):
    if k < 0:
        return k * x[1], k * x[0]
    return k * x[0], k * x[1]


def divide(x, k):
    require(k > 0, "nonpositive divisor")
    return x[0] // k, -((-x[1]) // k)


def mul(x, y):
    products = [a * b for a in x for b in y]
    return divide((min(products), max(products)), Q)


def sqrt_box(x):
    require(0 <= x[0] <= x[1], "invalid square root interval")
    lo = isqrt(x[0] * Q)
    hi = isqrt(x[1] * Q)
    if hi * hi < x[1] * Q:
        hi += 1
    return lo, hi


def lower_abs(x):
    """Minimum distance from zero, in units of 1/Q."""
    return max(0, x[0], -x[1])


def upper_abs(x):
    return max(-x[0], x[1])


def powers(x):
    table = [ONE]
    for _ in range(5):
        table.append(mul(table[-1], x))
    return table


def roots_and_powers():
    """Enclose powers 0 through 5 of alpha, beta and the upper-half-plane root."""
    root13 = sqrt_box(scale(13, ONE))
    w = divide(add(ONE, root13), 2)
    disc = sqrt_box(add(mul(w, w), scale(-4, ONE)))
    alpha = divide(add(w, disc), 2)
    beta = divide(add(w, neg(disc)), 2)
    real = divide(add(ONE, neg(root13)), 4)
    imag = sqrt_box(add(ONE, neg(mul(real, real))))
    require(17 * Q < 10 * alpha[0] and alpha[1] < 2 * Q, "alpha bounds")
    require(Q < 2 * beta[0] and 5 * beta[1] < 3 * Q, "beta bounds")
    require(-2 * Q < 3 * real[0] and real[1] < 0, "real part of gamma")
    require(imag[0] > 0 and 9 * imag[0]**2 > 5 * Q**2, "imaginary part of gamma")

    # gx[j] and gy[j] enclose the real and imaginary parts of gamma^j.
    gx, gy = [ONE], [ZERO]
    for _ in range(5):
        x, y = gx[-1], gy[-1]
        gx.append(add(mul(x, real), neg(mul(y, imag))))
        gy.append(add(mul(x, imag), mul(y, real)))
    return powers(alpha), powers(beta), gx, gy


def evaluate(coeffs, table):
    """Coefficients are listed in increasing order of degree."""
    require(len(coeffs) <= len(table), "incomplete power table")
    value = ZERO
    for j, c in enumerate(coeffs):
        value = add(value, scale(c, table[j]))
    return value


def directions():
    """Unit vectors at angles k*pi/4, starting at the positive real axis."""
    s = divide(sqrt_box(scale(2, ONE)), 2)
    return [(ONE, ZERO), (s, s), (ZERO, ONE), (neg(s), s),
            (neg(ONE), ZERO), (neg(s), neg(s)), (ZERO, neg(ONE)), (s, neg(s))]


def block_intervals(tables):
    """Certify five-digit blocks at both endpoints of each closed sector."""
    _, beta, gx, gy = tables
    rays = directions()
    sectors = [[] for _ in range(8)]
    for digits in product(DIGITS, repeat=5):
        x, y = evaluate(digits, gx), evaluate(digits, gy)
        norm_sq = add(mul(x, x), mul(y, y))
        valid = []
        for u, v in rays:
            dot = add(mul(x, u), mul(y, v))
            gain = add(scale(6, dot), neg(norm_sq))
            # Test 6 Re(conj(ray) P(gamma)) - |P(gamma)|^2 >= 1/100.
            valid.append(100 * gain[0] >= Q)
            require(valid[-1] or 100 * gain[1] < Q, "ambiguous gain comparison")

        # If P(beta) lies in [lo,hi] and beta^5 in [a,b], the interval
        # [hi-2a,lo+2a] lies INSIDE the true interval P(beta) +/- 2 beta^5.
        lo, hi = evaluate(digits, beta)
        a, b = beta[5]
        left, right = hi - 2 * a, lo + 2 * a
        require(left <= right, "empty inner interval")
        if min(digits) >= 0:
            require(lo - 2 * b > -2 * Q, "nonnegative block can reach -2")
        for k in range(8):
            if valid[k] and valid[(k + 1) % 8]:
                sectors[k].append((left, right, digits))
    return sectors


def cover(intervals):
    """Extend a closed chain from -2 as far as possible at each step."""
    front, count = -2 * Q, 0
    while front < 2 * Q:
        ends = [right for left, right, _ in intervals if left <= front < right]
        if not ends:
            return None
        front = max(ends)
        count += 1
    return count


def check_interpolation(tables):
    """Bound the four coordinates of a terminal state by interpolation."""
    # Use one real coordinate for a real root and two for a complex root.
    alpha, beta, gx, gy = tables
    for components, bound in [((alpha,), 6), ((beta,), 2), ((gx, gy), 5)]:
        # g'(s) = 4 s^3 - 3 s^2 - 2 s - 1 at the root s.
        derivative = [evaluate((-1, -2, -3, 4), t) for t in components]
        require(sum(lower_abs(x)**2 for x in derivative) > (bound * Q)**2,
                "derivative bound")
        # Coefficients of g(z)/(z-s), expressed as polynomials in s.
        for c in [(-1, -1, -1, 1), (-1, -1, 1), (-1, 1), (1,)]:
            size_sq = sum(upper_abs(evaluate(c, t))**2 for t in components)
            require(16 * size_sq <= 81 * Q**2, "quotient coefficient bound")
    # Both complex roots contribute the same bound.
    total = Fraction(9, 4) * (Fraction(2, 6) + Fraction(2, 2) + Fraction(6, 5))
    require(total == Fraction(57, 10) < 6, "coefficient search range")


def terminal_candidates(tables):
    """Retain an OUTER approximation to the terminal set, then check inclusion."""
    alpha, beta, gx, gy = tables
    targets = set()
    for c in product(range(-5, 6), repeat=4):
        a, b = evaluate(c, alpha), evaluate(c, beta)
        if max(lower_abs(a), lower_abs(b)) > 2 * Q:
            continue
        x, y = evaluate(c, gx), evaluate(c, gy)
        if lower_abs(x)**2 + lower_abs(y)**2 > 9 * Q**2:
            continue
        # Even the farthest corners of the surviving boxes satisfy the bounds.
        require(max(upper_abs(a), upper_abs(b)) <= 2 * Q, "real terminal bound")
        require(upper_abs(x)**2 + upper_abs(y)**2 <= 9 * Q**2,
                "complex terminal bound")
        targets.add(c)
    return targets


def step(c, digit):
    """Coordinates of alpha*x + digit modulo g in ascending degree order."""
    a, b, v, d = c
    return digit - d, a + d, b + d, v + d


def terminal_check(tables):
    targets = terminal_candidates(tables)
    require(len(targets) == 45, "terminal count")
    # Leading zeros allow all shorter words at each length.
    states = {(0, 0, 0, 0)}
    missing = [len(targets - states)]
    for length in range(1, 9):
        states = {step(c, d) for c in states for d in DIGITS}
        missing.append(len(targets - states))
        if length == 7:
            require(targets - states == {(0, -2, -1, 1), (0, 2, 1, -1)},
                    "unexpected missing states at length seven")
    require(targets <= states, "missing eight-digit expansion")
    require(len(states) == 2901, "distinct states at length eight")
    require(missing == [44, 42, 38, 32, 24, 18, 10, 2, 0], "missing counts")
    return len(targets), len(states), missing


def main():
    tables = roots_and_powers()
    sectors = block_intervals(tables)
    sizes = [len(sector) for sector in sectors]
    chains = [cover(sector) for sector in sectors]
    require(sizes == [74, 61, 65, 77, 74, 61, 65, 77], "sector block counts")
    require(None not in chains, "incomplete coverage of [-2,2]")
    require(chains == [20] * 8, "sector chain lengths")
    for sector in sectors:
        nonnegative = [entry for entry in sector if min(entry[2]) >= 0]
        require(cover(nonnegative) is None, "one-sided alphabet control")

    check_interpolation(tables)
    targets, states, missing = terminal_check(tables)
    print("blocks by sector", sizes)
    print("chain lengths", chains)
    print("terminal candidates", targets, "distinct states at length 8", states)
    print("missing at lengths 0..8", missing)
    print("PASS: full closed interval in each of 8 sectors and all terminal states")


if __name__ == "__main__":
    main()
