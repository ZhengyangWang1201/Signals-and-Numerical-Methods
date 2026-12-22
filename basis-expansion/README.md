# Signal Approximation with Basis Expansions

A numerical study of signal approximation using orthogonal and non-orthogonal bases. The Mathcad 15 worksheet computes reconstructions and integrated squared errors; the calculations were independently checked in Python.

## Approach

The study uses tenth-order Legendre and Chebyshev polynomial expansions, a non-orthogonal polynomial expansion, and Bessel J0 and J1 expansions using 20 positive roots. Legendre and the non-orthogonal basis use f(x) = x cos(2x) + 0.5 on [-pi, pi]. The Chebyshev and Bessel cases use separate target functions.

## Results

Integrated squared errors reported by the calculations: Legendre 0.00225039843; Chebyshev 1.40091e-8; non-orthogonal basis 0.00225039843; Bessel J0 3.84208e-5; Bessel J1 3.81949e-5.

The cases use different functions and intervals, so these values are not a single like-for-like ranking. The Legendre and non-orthogonal expansions use the same target and interval.

## Tools

Mathcad 15 for the calculations and plots; Python for independent numerical verification.
