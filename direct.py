"""Independent stationary Lyapunov equations for periodic rings and a scalar crossing."""

import numpy as np
import mpmath as mp
from scipy.linalg import solve_continuous_lyapunov


def order(word):
    return (12 if len(word) >= 6 else 24) * len(word)


def covariance(b, word, mul=1):
    # Ring length a multiple of the word length.
    n = order(word) * mul
    hot = np.tile(np.array([s == "+" for s in word]), n // len(word))
    I = np.eye(n)
    W = (3 + 2 * b) * I
    for j in [-1, 1]:
        W -= np.roll(I, j, axis=1) + b * np.roll(I, 2 * j, axis=1)
    L = np.block([[0 * I, I], [-W, -I]])
    G = np.diag(np.r_[np.zeros(n), -2 * (1 + hot)])
    answer = solve_continuous_lyapunov(L, G)
    return (2 - np.diag(answer)[n:][hot]).sum() / n


def mode(k, b):
    return 1 + 4 * np.sin(k / 2) ** 2 + 4 * b * np.sin(k) ** 2


def spectral(b, word, n=0):
    freq = 2 * np.pi * np.arange(len(word)) / len(word)
    x = (np.array(list(word)) == "+").astype(float)
    kval = (
        2 * np.pi * np.arange(n) / n
        if n
        else 2 * np.pi * (np.arange(2048) + 0.375) / 2048
    )
    one = mode(kval, b)
    two = mode(kval[:, None] + freq, b)
    W = (one[:, None] - two) ** 2
    score = np.mean(W / (W + 2 * (one[:, None] + two)), axis=0)
    return score @ abs(np.fft.fft(x) / len(word)) ** 2


def gap(b):
    def integrand(k):
        X = lambda t: 1 + 4 * mp.sin(t / 2) ** 2 + 4 * b * mp.sin(t) ** 2

        def term(q):
            x, y = X(k), X(k + q)
            return (x - y) ** 2 / ((x - y) ** 2 + 2 * (x + y))

        return (term(mp.pi / 2) - term(mp.pi)) / (8 * mp.pi)

    return mp.quad(integrand, [mp.pi * j / 4 for j in range(9)])


def check():
    for i in [0, 256, 966, 1024, 1536, 2048]:
        b = i / 1024
        for word in ["+-", "++--", "+--", "++-+--", "-+++---"]:
            assert abs(covariance(b, word) - spectral(b, word, order(word))) < 1e-12
            assert abs(covariance(b, word, 2) - spectral(b, word)) < 1e-12
    print(
        "30 finite rings matched discrete modes and 30 doubled rings matched continuum estimates within 1e-12."
    )
    mp.mp.dps = 44
    value = gap(mp.mpf("0.94328379892982492"))
    assert abs(value) < mp.mpf("3e-19")
    print("Independent quadrature at the rounded switch gave |B-A| below 3e-19.")


if __name__ == "__main__":
    check()
