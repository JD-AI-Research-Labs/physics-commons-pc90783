# SPDX-License-Identifier: Apache-2.0
"""Optional floating-point sign and normalization check of (D5), using Python 3."""
from math import erfc, exp, expm1, fsum, log1p, pi, sqrt


def check(t):
    def centered(a):
        return log1p(expm1(t) * a) - t * a

    def derivative(a):
        return expm1(t) / (1 + expm1(t) * a) - t

    # Integrate the disk coefficients 2 pi p and 2 pi q on a truncated mesh.
    p, q = 0.0, 0.0
    for i in range(-12000, 12001):
        x = i / 1000
        a = erfc(x / sqrt(2)) / 2
        p += centered(a) / 1000
        q += derivative(a) * (x * x + 2) / 6 * exp(-x * x / 2) / sqrt(2 * pi) / 1000
    print(t, p, q)

    # Direct sum from the independent Bernoulli representation.
    for radius in (20, 80, 320, 1280):
        n = radius**2
        r = 12 * radius
        weights = [0.0] * (2 * r + 1)
        weights[r] = 1
        for i in range(1, r + 1):
            weights[r + i] = weights[r + i - 1] * (n / (n + i))
            weights[r - i] = weights[r - i + 1] * ((n - i + 1) / n)
        total = fsum(weights)
        a = 0.0
        pressure = 0.0
        for weight in reversed(weights):
            a += weight / total
            pressure += centered(a)
        error = pressure - radius * p - q
        print(radius, error)
        assert abs(error) < 0.03 / radius
    return p, q


if __name__ == "__main__":
    left = check(-1.2)
    right = check(1.2)
    assert abs(left[0] - right[0]) + abs(left[1] + right[1]) < 1e-12
