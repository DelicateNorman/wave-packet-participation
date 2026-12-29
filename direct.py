"""Independent quadrature, trigonometric interpolation, and time evolution."""

import json
from pathlib import Path
import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.fft import fft

mp.mp.dps = 60


def model(endpoint):
    p = mp.pi
    c = p if endpoint else mp.mpf(63) / 20
    b = 0 if endpoint else mp.mpf(1) / 40

    def transform(x):
        def mode(m):
            return (mp.sinc((x - m * p) / 2) + mp.sinc((x + m * p) / 2)) / 2

        return mode(1) + b * mode(3)

    D = mp.quad(lambda x: (c * c - x * x) * transform(x) ** 2, [0, c])
    return 2 * c * transform(c) ** 2 / D


def sampled(r):
    # Sample p directly by a Fourier transform. Compute the primitive by integration.
    c = 3.15
    a = c / r
    j = np.arange(-r // 2 + 1, r // 2)
    d = np.cos(np.pi * j / r) + np.cos(3 * np.pi * j / r) / 40

    def p(x):
        return 2 * r * (np.cos(x * j) @ d) ** 2

    n = 8 * r
    u = np.arange(n) * 2 * np.pi / n
    raw = 2 * r * abs(fft(d, n)) ** 2
    adj = np.mean((np.cos(u) - np.cos(a)) * raw) / np.cos(a)
    assert adj > 0
    slope = (np.cos(u) - np.cos(a)) * (raw + adj)
    b = 2 * fft(slope).real[1 : r + 1] / n / np.arange(1, r + 1)
    peak = quad(lambda x: (np.cos(x) - np.cos(a)) * (p(x) + adj), 0, a)[0]
    speed = np.linalg.norm(b) / np.sqrt(2) / peak
    curv = np.sin(a) * (p(a) + adj) / peak / r**2
    return curv, speed, adj


def evolution(w):
    # v(k) proportional to sin k + w sin(2k), w=0 or 1/5.
    a = np.arccos(4 * w / (1 + np.sqrt(1 + 32 * w * w)))
    m = np.sin(a) + w * np.sin(2 * a)
    expected = m / (np.sin(a) + 4 * w * np.sin(2 * a))

    def signal(t):
        n = 8 * int(t)
        k = 2 * np.pi * np.arange(n) / n
        e = -(np.cos(k) + w * np.cos(2 * k) / 2) / m
        p = (abs(fft(np.exp(-1j * t * e))) / n) ** 2
        assert abs(sum(p) - 1) < 1e-10
        return t * np.pi**2 * (p @ p)

    # Keep the raw estimate. Also average over four offsets spanning
    # phases 0, pi/2, pi, 3pi/2 of the second stationary interference harmonic at y=0.
    def fits(t):
        times = t + np.arange(4) * np.pi * m / 8
        return np.array([signal(x) for x in times]), np.log(times)

    s, u = fits(4096)
    t, v = fits(65536)
    raw = (t[0] - s[0]) / (v[0] - u[0])
    avg = np.mean(t - s) / np.mean(v - u)
    print(
        "second harmonic",
        w,
        "raw slope",
        round(raw, 9),
        "averaged",
        round(avg, 9),
        "target",
        round(expected, 9),
    )
    assert abs(avg - expected) < 1e-5


if __name__ == "__main__":
    data = json.loads(Path("values.json").read_text())
    for key in ("endpoint", "trial"):
        val = model(key == "endpoint")
        assert mp.mpf(data[key][0][0]) < val < mp.mpf(data[key][0][1])
        print(key, mp.nstr(val, 18))
    for r in (8, 16, 32, 64, 128, 256):
        q, s, adj = sampled(r)
        for v, pair in zip((q, s), data[str(r)]):
            assert abs(v - np.mean(np.array(pair, float))) < 1e-10
        print(
            r,
            "curvature",
            round(q, 10),
            "speed",
            round(s, 10),
            "correction",
            round(adj, 8),
        )
    for w in (0, 0.2):
        evolution(w)
