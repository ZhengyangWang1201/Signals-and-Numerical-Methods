"""Recompute the degree-10 projection using NumPy, without Mathcad."""
import numpy as np
from numpy.polynomial.legendre import leggauss, legvander


def projection_error(nodes):
    u, weights = leggauss(nodes)
    x = np.pi * u
    signal = x * np.cos(2 * x) + 0.5
    basis = legvander(u, 10)
    # The Legendre norm on [-1, 1] is 2 / (2n + 1).
    coefficients = (weights * signal) @ basis * (2 * np.arange(11) + 1) / 2
    residual = signal - basis @ coefficients
    return np.pi * (weights @ (residual ** 2))


if __name__ == "__main__":
    for count in (64, 100, 160):
        error = projection_error(count)
        print(f"{count:3d} nodes    integrated squared error = {error:.12g}")
        np.testing.assert_allclose(error, 0.00225039843, rtol=1e-8, atol=0)
