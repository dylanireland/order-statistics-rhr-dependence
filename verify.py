#!/usr/bin/env python3
"""Check of the comparison of pairs of order statistics for all samples of at most N elements.

    python3 verify.py

Python 3.8 or later, no packages, about half a minute. The last line has to be CONFIRMED.

The program works from the definition of the two orders. The parent law is uniform on (0,1), and all numbers are
whole numbers: a real number is enclosed between two multiples of 2^-B, and every function that occurs is evaluated
so that the result is again a pair of bounds. An inequality counts as shown only if it follows from the bounds. So
for the listed levels the inequalities are proved, there is no rounding error.

Facts about uniform samples that are used, for i < j:
  given U_{i:n} = s, the j-th order statistic is s + (1-s) times the (j-i)-th order statistic of n-i uniform variables,
  given U_{j:n} = t, the i-th order statistic is t times the i-th order statistic of j-1 uniform variables.
"""
import json
import os
import sys
from fractions import Fraction
from math import comb

B = 128
ONE = 1 << B
HERE = os.path.dirname(os.path.abspath(__file__))


def need(condition, text):
    if not condition:
        print("ERROR:", text)
        sys.exit(1)


def tail_numerator(a, m, x):
    """2^(B m) times P(at least a of m independent uniform variables are below x / 2^B), exactly."""
    y = ONE - x
    total = 0
    for k in range(a, m + 1):
        total += comb(m, k) * x ** k * y ** (m - k)
    return total


def tail(a, m, x, up):
    """Lower (up = 0) or upper (up = 1) bound, a multiple of 2^-B, of the same probability."""
    if x <= 0:
        return 0
    if x >= ONE:
        return ONE
    value = tail_numerator(a, m, x)
    shift = B * (m - 1)
    return (value + (1 << shift) - 1 if up else value) >> shift


quantiles = {}


def quantile(a, m, level):
    """The largest x with P(a-th order statistic of m uniform variables <= x / 2^B) < level: the quantile of this
    level lies between x / 2^B and (x + 1) / 2^B."""
    key = (a, m, level)
    if key not in quantiles:
        low, high = 0, ONE
        right = level.numerator << (B * m)
        while high - low > 1:
            middle = (low + high) // 2
            if level.denominator * tail_numerator(a, m, middle) < right:
                low = middle
            else:
                high = middle
        quantiles[key] = low
    return quantiles[key]


def floor_div(a, b):
    return a // b


def ceil_div(a, b):
    return -((-a) // b)


def upper_given_lower(i, j, n, p, q, u):
    """Bounds of H_[q] o H_[p]^{-1}(u) for the j-th order statistic given the i-th one, i < j.
    With s, t the p- and q-quantile of U_{i:n} and y the u-quantile of the (j-i)-th of n-i uniform variables this is
    P(that variable <= z), z = (s + (1-s) y - t) / (1-t) = 1 - (1-s)(1-y)/(1-t)."""
    s, t, y = quantile(i, n, p), quantile(i, n, q), quantile(j - i, n - i, u)
    ratio_low = floor_div(ONE * (ONE - s - 1), ONE - t)
    ratio_high = ceil_div(ONE * (ONE - s), ONE - t - 1)
    z_low = ONE - ceil_div(ratio_high * (ONE - y), ONE)
    z_high = ONE - floor_div(ratio_low * (ONE - y - 1), ONE)
    return tail(j - i, n - i, z_low, 0), tail(j - i, n - i, z_high, 1)


def lower_given_upper(i, j, n, p, q, u):
    """Bounds of S_[q] o S_[p]^{-1}(u), S = 1 - H, for the i-th order statistic given the j-th one, i < j.
    With s, t the p- and q-quantile of U_{j:n} and y the (1-u)-quantile of the i-th of j-1 uniform variables this is
    P(that variable > z), z = s y / t."""
    s, t, y = quantile(j, n, p), quantile(j, n, q), quantile(i, j - 1, 1 - u)
    z_low = floor_div(s * y, t + 1)
    z_high = ceil_div((s + 1) * (y + 1), t)
    return ONE - tail(i, j - 1, z_high, 1), ONE - tail(i, j - 1, z_low, 0)


def triples(top):
    return [(i, j, n) for n in range(2, top + 1) for i in range(1, n) for j in range(i + 1, n + 1)]


def show_theorems(top, levels_p, levels_u):
    """All pairs of triples (i,j,n) != (i',j',n') with the conditions of the theorems, all p < q and u < v of the lists."""
    ts = triples(top)
    pq = [(p, q) for p in levels_p for q in levels_p if p < q]
    first = {t: [[upper_given_lower(*t, p, q, u) for u in levels_u] for p, q in pq] for t in ts}
    second = {t: [[lower_given_upper(*t, p, q, u) for u in levels_u] for p, q in pq] for t in ts}
    k = len(levels_u)
    count = {"pairs, upper given lower": 0, "of these not covered in 2008": 0, "inequalities": 0, "left side 0": 0,
             "pairs, lower given upper": 0, "inequalities, second theorem": 0}
    control = [0, 0, 0]
    for x in ts:
        i, j, n = x
        for y in ts:
            if x == y:
                continue
            i1, j1, n1 = y
            c = (i1 <= i, n - i <= n1 - i1, n1 - j1 <= n - j)
            if all(c):
                need(j - i <= j1 - i1, "the condition on j - i follows from the others")
                count["pairs, upper given lower"] += 1
                if not (j - i == 1 or (j == n and j1 == n1)):
                    count["of these not covered in 2008"] += 1
                for m in range(len(pq)):
                    f, g = first[x][m], first[y][m]          # f belongs to the more dependent pair
                    for a in range(k):
                        need(f[a][1] <= g[a][0] or f[a][1] == 0, "more SI %s %s" % (x, y))
                        for b in range(a + 1, k):
                            if f[a][1] == 0:                 # the left side is 0
                                count["left side 0"] += 1
                                continue
                            need(f[a][1] * g[b][1] < f[b][0] * g[a][0], "more RHR %s %s" % (x, y))
                            count["inequalities"] += 1
            elif c.count(False) == 1:
                # control: exactly one condition fails; look for a proved violation of the inequality
                if any(f[a][0] * g[b][0] > f[b][1] * g[a][1] for f, g in zip(first[x], first[y])
                       for a in range(k) for b in range(a + 1, k)):
                    control[c.index(False)] += 1
            if i1 <= i and j <= j1 and n1 - j1 <= n - j:
                count["pairs, lower given upper"] += 1
                for m in range(len(pq)):
                    f, g = second[x][m], second[y][m]
                    for a in range(k):
                        for b in range(a + 1, k):            # levels_u[a] < levels_u[b]
                            need(f[b][1] * g[a][1] < f[a][0] * g[b][0], "more HR %s %s" % (x, y))
                            count["inequalities, second theorem"] += 1
    print("samples of at most %d elements, levels p, q in {%s}, levels u, v in {%s}" % (
        top, ", ".join(map(str, levels_p)), ", ".join(map(str, levels_u))))
    for key in count:
        print("  %-34s %8d" % (key, count[key]))
    print("  control, only one condition violated: pairs with a proved failure of the inequality:", control)
    need(min(control) > 0, "the control finds no failure, so the test shows nothing")


def show_example(data):
    """The table of the introduction: n = 3, p = 1/9, q = 8/9."""
    p, q = Fraction(1, 9), Fraction(8, 9)
    print("example with n = 3, p = 1/9, q = 8/9: level u, value for (X_2:3 | X_1:3), value for (X_3:3 | X_1:3)")
    old = None
    for row in data["table"]:
        root = Fraction(row["root"])
        u = root * root
        want = max(Fraction(0), 4 * u - 3), max(Fraction(0), 2 * root - 1) ** 2
        need([str(float(w)) for w in want] == [str(float(Fraction(x))) for x in row["values"]], "the printed table")
        if u < 1:
            for j, w in ((2, want[0]), (3, want[1])):
                low, high = upper_given_lower(1, j, 3, p, q, u)
                need(low <= w * ONE <= high and high - low < 1 << 20, "closed form in the example")
        quotient = want[0] / want[1]
        need(old is None or quotient > old, "the quotient increases")
        old = quotient
        print("  u = %-7s %-7s %-7s quotient %.4f" % (float(u), float(want[0]), float(want[1]), quotient))
    # the hazard rate version fails for the same two pairs: with survival functions the quotient has to be nonincreasing
    rows = []
    for root in ("0.98", "0.9", "0.5"):
        r = Fraction(root)
        level = 1 - r * r
        rows.append((level, (1 - max(Fraction(0), 4 * r * r - 3)) / (1 - max(Fraction(0), 2 * r - 1) ** 2)))
    need(rows[0][0] < rows[1][0] < rows[2][0] and rows[0][1] < rows[1][1] > rows[2][1], "hazard rates")
    print("  survival functions: quotients %s at the levels %s, not monotone" % (
        ", ".join("%.4f" % b for a, b in rows), ", ".join(str(float(a)) for a, b in rows)))


def show_convex_order(data):
    """X_{3:3} is not smaller than X_{2:3} in the convex transform order. With a = e^{-x}, b = e^{-y} the equation
    P(X_{3:3} > x) = P(X_{2:3} > y) reads 3a - 3a^2 + a^3 = 3b^2 - 2b^3, and the right side increases on (0,1)."""
    bounds = []
    for row in data["convex"]:
        a, low, high = (Fraction(row[k]) for k in ("a", "b_low", "b_high"))
        left = 3 * a - 3 * a ** 2 + a ** 3
        need(3 * low ** 2 - 2 * low ** 3 < left < 3 * high ** 2 - 2 * high ** 3, "bounds of b")
        bounds.append((a, low, high))
    (a1, l1, h1), (a2, l2, h2), (a3, l3, h3) = bounds
    need(a1 * a3 == a2 ** 2, "the three points x are equally spaced")
    need(l1 * l3 > h2 ** 2, "y at the middle is larger than the mean of the two others")
    print("convex transform order: b1 b3 > %s > %s > b2^2, so y(x) is not convex" % (float(l1 * l3), float(h2 ** 2)))


def main():
    with open(os.path.join(HERE, "example.json")) as handle:
        data = json.load(handle)
    f = Fraction
    show_theorems(7, [f(1, 1000), f(1, 9), f(1, 2), f(8, 9), f(999, 1000)],
                  [f(1, 100), f(1, 10), f(1, 4), f(1, 2), f(3, 4), f(9, 10), f(99, 100), f(9999, 10000)])
    show_example(data)
    show_convex_order(data)
    print("CONFIRMED")


if __name__ == "__main__":
    main()
