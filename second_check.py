#!/usr/bin/env python3
"""Second check: exponential parent law, random parameters, and every step of the proof.

    python3 second_check.py

Python 3.8 or later, no packages, less than a minute. The last line has to be CONFIRMED.

This program shares no code with verify.py. It works with decimal numbers of 60 digits. The laws of the exponential
order statistics and of the sums with one or two additional exponential variables are written as sums of exponential
functions. Differences that are tested for their sign are far larger than the rounding errors.
"""
import random
from decimal import Decimal as D
from decimal import getcontext
from fractions import Fraction

getcontext().prec = 60
random.seed(20261224)
TINY = D(10) ** -35


class Failure(Exception):
    pass


def claim(ok, *what):
    if not ok:
        raise Failure(" ".join(str(w) for w in what))


def uniform(a, b):
    return D(a) + (D(b) - D(a)) * D(random.randrange(1, 10 ** 12)) / D(10 ** 12)


def level():
    """a random number in (0,1), often close to 0 or 1"""
    t = uniform(-9, 9) if random.random() < 0.7 else uniform(-2, 2)
    return 1 / (1 + t.exp())


# ---------------------------------------------------------------- order statistics of exponential samples

class OrderStatistic:
    """X_{r:N}: P(X > x) is a polynomial in a = e^{-x}, from the partial fractions of a sum of exponentials."""

    def __init__(self, r, size):
        self.rates = list(range(size - r + 1, size + 1))
        self.weights = []
        for k in self.rates:
            w = Fraction(1)
            for l in self.rates:
                if l != k:
                    w *= Fraction(l, l - k)
            self.weights.append(w)
        claim(sum(self.weights) == 1, "weights")
        # the density -d/dx P(X > x) = sum k w_k a^k has to be C a^{N-r+1} (1-a)^{r-1}
        first = self.rates[0] * self.weights[0]
        binomial = 1
        for t, (k, w) in enumerate(zip(self.rates, self.weights)):
            claim(k * w == first * (-1) ** t * binomial, "density of an order statistic")
            binomial = binomial * (r - 1 - t) // (t + 1)
        self.w = [D(w.numerator) / D(w.denominator) for w in self.weights]

    def survival(self, a):
        if a >= 1:
            return D(1)
        return sum(w * a ** k for w, k in zip(self.w, self.rates))

    def point(self, u):
        """a = e^{-x} for the u-quantile x"""
        low, high = D(0), D(1)
        for _ in range(150):
            mid = (low + high) / 2
            if self.survival(mid) < 1 - u:
                low = mid
            else:
                high = mid
        for _ in range(3):                                      # Newton steps
            slope = sum(w * k * mid ** (k - 1) for w, k in zip(self.w, self.rates))
            mid -= (self.survival(mid) - (1 - u)) / slope
        return mid

    def far_point(self, s):
        """a = e^{-x} with P(X > x) = s for a very small s: the first term dominates, Newton steps from there"""
        a = (s / self.w[0]) ** (1 / D(self.rates[0]))
        for _ in range(12):
            slope = sum(w * k * a ** (k - 1) for w, k in zip(self.w, self.rates))
            a -= (self.survival(a) - s) / slope
        claim(abs(self.survival(a) / s - 1) < TINY, "far point")
        return a


cache = {}


def law(r, size):
    if (r, size) not in cache:
        cache[r, size] = OrderStatistic(r, size)
    return cache[r, size]


def random_pairs(top):
    """(i,j,n), (i',j',n') with i' <= i, n-i <= n'-i', n'-j' <= n-j"""
    while True:
        n, n1 = random.randint(2, top), random.randint(2, top)
        i, i1 = random.randint(1, n - 1), random.randint(1, n1 - 1)
        j, j1 = random.randint(i + 1, n), random.randint(i1 + 1, n1)
        if i1 <= i and n - i <= n1 - i1 and n1 - j1 <= n - j and (i, j, n) != (i1, j1, n1):
            return (i, j, n), (i1, j1, n1)


def test_theorems(rounds, top):
    smallest = [D(1), D(1)]
    zero = 0
    for _ in range(rounds):
        x, y = random_pairs(top)
        p, q = sorted((level(), level()))
        u, v = sorted((level(), level()))
        plus, minus = [], []
        for i, j, n in (x, y):
            first, second = law(i, n), law(j - i, n - i)
            shift = first.point(p) / first.point(q)             # e^c with c = xi_q - xi_p
            claim(shift > 1, "quantiles")
            points = second.point(u), second.point(v)
            plus.append([1 - second.survival(a * shift) for a in points])
            minus.append([1 - second.survival(a / shift) for a in points])
        (a, b), (c, d) = plus                                   # Phi(u), Phi(v) of the two pairs, shift c > 0
        claim(a <= c + TINY, "more SI", x, y)
        if a == 0:
            zero += 1
        else:
            margin = 1 - a * d / (b * c)
            claim(margin > TINY, "more RHR", x, y, p, q, u, v)
            smallest[0] = min(smallest[0], margin)
        (a, b), (c, d) = minus                                  # the same with shift c < 0: reversed
        margin = 1 - b * c / (a * d)
        claim(margin > TINY, "more HR for the reflected pairs", x, y, p, q, u, v)
        smallest[1] = min(smallest[1], margin)
    print("theorems: %d random pairs of triples with n, n' <= %d, left side 0 in %d; smallest relative margins %.1e, %.1e"
          % (rounds, top, zero, smallest[0], smallest[1]))


# ---------------------------------------------------------------- one additional exponential variable

class Sum:
    """X with density proportional to (1-e^{-x})^{r-1} e^{-px}, and X + theta E, X + theta (E + E'), kappa = 1/theta.
    The parameter p is called a in the paper."""

    def __init__(self, r, p, kappa):
        self.r, self.p, self.kappa = r, p, kappa
        self.terms = []
        c = D(1)
        for t in range(r):
            self.terms.append((p + t, c))
            c = -c * (r - 1 - t) / (t + 1)
        self.norm = 1 / sum(c / a for a, c in self.terms)
        claim(all(kappa != a for a, c in self.terms), "kappa is one of the rates")

    def values(self, y):
        """f, g, g2, F, G at y"""
        k, ek = self.kappa, (-self.kappa * y).exp()
        f = g = h = big = D(0)
        for a, c in self.terms:
            ea = (-a * y).exp()
            d = k - a
            f += c * ea
            g += c * k * (ea - ek) / d
            h += c * k * k * ((ea - ek) / d - y * ek) / d
            big += c * (1 - ea) / a
        n = self.norm
        return n * f, n * g, n * h, n * big, n * (big - g / k)

    def quantities(self, y):
        f, g, h, _, big = self.values(y)
        k, w = self.kappa, 1 / (y.exp() - 1)
        q0 = k + (self.r - 1) * w - self.p
        q1, q2 = k * f / g, k * g / h
        return {"w": w, "Q0": q0, "Q1": q1, "Q2": q2, "P0": (self.r - 1) * w * (1 + w), "P1": q1 * (q1 - q0),
                "P2": q2 * (q2 - q1), "m": h / g, "rho": g / big, "sigma": k + g / big}

    def shift(self, y, c):
        """W_c(y) = rho(y-c) (m(y) - m(y-c))"""
        a, b = self.quantities(y), self.quantities(y - c)
        return b["rho"] * (a["m"] - b["m"])

    def quantile(self, u, which):
        low, high = D(0), D(1)
        while self.values(high)[which] < u:
            high *= 2
        for _ in range(60):
            mid = (low + high) / 2
            if self.values(mid)[which] < u:
                low = mid
            else:
                high = mid
        for _ in range(4):
            v = self.values(mid)
            mid -= (v[which] - u) / v[which - 3]
        return mid


def random_sum(number):
    r = 1 + number % 7
    p = D(random.randint(1, 8)) if number % 2 else uniform("0.1", 8)
    border = number % 3 == 0 and p > 1
    kappa = p - 1 if border else max(p - 1, D("0.05")) + uniform("0.01", 6)
    if any(abs(kappa - p - t) < D("0.001") for t in range(r)):
        kappa += D("0.0123")
    return Sum(r, p, kappa), border


def test_steps(rounds):
    border = 0
    least = {"P1 - P0": D(1), "P2 - P1": D(1), "sigma - Q2": D(1)}
    for number in range(rounds):
        s, b = random_sum(number)
        border += b
        where = "r=%d p=%s kappa=%s" % (s.r, s.p, s.kappa)
        ys = sorted(D(10) ** uniform(-2, "1.2") for _ in range(4))
        qs = [s.quantities(y) for y in ys]
        for y, q in zip(ys, qs):
            claim(q["P0"] < q["P1"] < q["P2"], "P0 < P1 < P2", where, y)
            claim(q["sigma"] > q["Q2"], "sigma > Q2", where, y)
            least["P1 - P0"] = min(least["P1 - P0"], 1 - q["P0"] / q["P1"])
            least["P2 - P1"] = min(least["P2 - P1"], 1 - q["P1"] / q["P2"])
            least["sigma - Q2"] = min(least["sigma - Q2"], 1 - q["Q2"] / q["sigma"])
        # the differential equations, by central differences
        y, q = ys[2], qs[2]
        h = y * D(10) ** -10
        up, down = s.quantities(y + h), s.quantities(y - h)
        equations = {"Q0": -q["P0"], "Q1": q["Q1"] * (q["Q0"] - q["Q1"]), "Q2": q["Q2"] * (q["Q1"] - q["Q2"]),
                     "m": s.kappa - q["Q1"] * q["m"], "P0": -(1 + 2 * q["w"]) * q["P0"],
                     "rho": q["rho"] * (q["Q1"] - q["sigma"])}
        for name, value in equations.items():
            claim(abs((up[name] - down[name]) / (2 * h) - value) < D(10) ** -12 * (1 + 1 / y ** 5), "derivative of", name, where)
        # W_c is decreasing for c > 0 and increasing for c < 0
        c = ys[1] - ys[0]
        if c > D("1e-6"):
            a = [s.shift(t, c) for t in ys[1:]]
            claim(a[0] > a[1] > a[2] > 0, "W_c, c > 0", where)
            a = [s.shift(t - c, -c) for t in ys[1:]]
            claim(a[0] < a[1] < a[2] < 0, "W_c, c < 0", where)
    # behavior at 0: y Q_k tends to r-1+k, y^2 P_k tends to r-1+k
    for r in range(1, 7):
        for p, kappa in ((D(3), D(2)), (D("0.5"), D("0.2")), (D(2), D("9.5"))):
            y = D(10) ** -4
            q = Sum(r, p, kappa).quantities(y)
            for k in range(3):
                claim(abs(y * q["Q%d" % k] - (r - 1 + k)) < D("0.01"), "Q at 0")
                claim(abs(y * y * q["P%d" % k] - (r - 1 + k)) < D("0.01"), "P at 0")
    print("steps of the proof: %d cases, %d of them with kappa = a - 1; smallest relative gaps %s"
          % (rounds, border, ", ".join("%s %.1e" % z for z in least.items())))


def test_flow(rounds):
    """d/dtheta log G_theta(T(theta) - c) = W_c(T(theta)), and the inequality of the proposition."""
    worst = D(1)
    for number in range(rounds):
        s, _ = random_sum(number)
        theta = 1 / s.kappa
        u, v = sorted((level(), level()))
        c = s.quantile(u, 3) * uniform("0.1", "0.9")             # so F^{-1}(u) > c
        h = theta * D(10) ** -9
        for shift in (c, -c):
            logs = []
            for t in (theta - h, theta + h):
                z = Sum(s.r, s.p, 1 / t)
                logs.append(z.values(z.quantile(u, 4) - shift)[4].ln())
            left = (logs[1] - logs[0]) / (2 * h)
            right = s.shift(s.quantile(u, 4), shift)
            claim(abs(left - right) < D(10) ** -9 * (1 + abs(right)) * (1 + 1 / theta ** 4), "flow", s.r, s.p, s.kappa, left, right)
            f = [s.values(s.quantile(w, 3) - shift)[3] for w in (u, v)]
            g = [s.values(s.quantile(w, 4) - shift)[4] for w in (u, v)]
            margin = 1 - (f[0] * g[1]) / (f[1] * g[0]) if shift > 0 else 1 - (f[1] * g[0]) / (f[0] * g[1])
            claim(margin > TINY, "proposition", s.r, s.p, s.kappa, u, v, shift)
            worst = min(worst, margin)
    print("one additional variable: %d cases, both signs of c, smallest relative margin %.1e" % (rounds, worst))


def test_auxiliary(top):
    """X_{j:m} <=_c X_{i:n} fails for 2 <= i <= j, m-j < n-i: y(x) lies below its asymptote far out."""
    count = 0
    for n in range(2, top + 1):
        for i in range(2, n):
            for m in range(2, top + 1):
                for j in range(i, m + 1):
                    if m - j < n - i:
                        q, p = m - j + 1, n - i + 1
                        upper, lower = law(j, m), law(i, n)
                        line = [-lower.far_point(upper.survival(D(-t * p).exp())).ln() for t in (12, 13, 14)]
                        claim(2 * line[1] > line[0] + line[2], "auxiliary statement", i, n, j, m)
                        count += 1
    print("convex transform order: convexity fails in all %d cases with 2 <= i <= j, m-j < n-i, m, n <= %d" % (count, top))


# ---------------------------------------------------------------- the remarks in Section 7

def gamma_cdf(n, x):
    """P(E_1 + ... + E_n <= x) for independent standard exponential variables"""
    term = (n * x.ln() - x).exp()
    for k in range(2, n + 1):
        term /= k
    total, k = term, n
    while k < x or term > total * D(10) ** -55:
        k += 1
        term *= x / k
        total += term
    return total


def test_many_rates():
    """The proposition is false for some sums X of exponential variables: 100 variables with rate 1, mu = 1/1000."""
    n, mu, c = 100, D(1) / 1000, D(5)

    def first(x):
        return gamma_cdf(n, x)

    def second(x):                                              # X + E/mu, from G = F - g/mu
        return gamma_cdf(n, x) - (-mu * x).exp() * (1 - mu) ** -n * gamma_cdf(n, (1 - mu) * x)

    quotients = []
    for u in (D("0.001"), D("0.02")):
        value = []
        for law_of in (first, second):
            low, high = D(1), D(20000)
            for _ in range(170):
                mid = (low + high) / 2
                if law_of(mid) < u:
                    low = mid
                else:
                    high = mid
            value.append(law_of(mid - c))
        quotients.append(value[0] / value[1])
    claim(quotients[0] > quotients[1] * D("1.08"), "sum of many exponentials")
    print("100 equal rates, mu = 1/1000, c = 5: the quotient falls from %.4f at u = 0.001 to %.4f at v = 0.02" % tuple(quotients))


def compare_orders(top):
    """Not a proof: the orders SI and RHR for all pairs of different triples with n, n' <= top, on a grid of levels."""
    ps = [1 / (1 + D(-t).exp()) for t in range(-12, 13, 3)]
    us = [1 / (1 + D(-t).exp()) for t in range(-14, 17, 2)]
    triples = [(i, j, n) for n in range(2, top + 1) for i in range(1, n) for j in range(i + 1, n + 1)]
    table = {}
    for i, j, n in triples:
        first, second = law(i, n), law(j - i, n - i)
        first, points = [first.point(p) for p in ps], [second.point(u) for u in us]
        table[i, j, n] = [[1 - second.survival(a * first[s] / first[t]) for a in points]
                          for s in range(len(ps)) for t in range(s + 1, len(ps))]
    both = neither = sizes = 0
    for x in triples:
        for y in triples:
            if x == y:
                continue
            rows = list(zip(table[x], table[y]))                # x is the pair that should be more dependent
            si = all(a <= b + TINY for f, g in rows for a, b in zip(f, g))
            rhr = all(f[k] * g[k + 1] <= f[k + 1] * g[k] + TINY for f, g in rows for k in range(len(us) - 1))
            claim(si == rhr, "observation: SI and RHR agree", x, y)
            both += si
            neither += not si
            if x[:2] == y[:2] and x[2] == y[2] + 1:
                claim(si, "same ranks, larger sample", x, y)
                sizes += 1
    print("SI and RHR on a grid, all %d pairs of triples with n, n' <= %d: both hold in %d cases, neither in %d; "
          "same ranks, n+1 against n: both hold in all %d cases" % (both + neither, top, both, neither, sizes))


def main():
    test_theorems(500, 12)
    test_steps(210)
    test_flow(70)
    test_auxiliary(6)
    test_many_rates()
    compare_orders(6)
    print("CONFIRMED")


if __name__ == "__main__":
    main()
