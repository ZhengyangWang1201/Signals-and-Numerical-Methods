# Signal Approximation with Basis Expansions

For the target $`f(x)=x\cos(2x)+0.5`$ on $`[-\pi,\pi]`$, the degree-10 Legendre approximation has integrated squared error **0.00225039843**. The residual plot shows where the curves differ.

![Projection and residual](result.png)

```math
\hat f(x)=\sum_{n=0}^{10} a_n P_n(x/\pi),\qquad
a_n=\frac{2n+1}{2\pi}\int_{-\pi}^{\pi}f(x)P_n(x/\pi)\,dx
```

The chart uses 100-point Gauss–Legendre quadrature. The polynomial and Legendre bases span the same space at this degree, which explains their matching errors. The other targets differ, so their errors cannot rank all five methods.

[View calculations (PDF)](basis-expansion.pdf) · [Editable Mathcad worksheet](basis-expansion.xmcd)

The PDF displays saved Mathcad regions. Open the XMCD in Mathcad to change parameters and recalculate.

A numerical study of signal approximation using orthogonal and non-orthogonal bases. The Mathcad 15 worksheet computes reconstructions and integrated squared errors; the calculations were independently checked in Python.

## Saved results

Only the first row is plotted above. The residual uses signal units. The table integrates its square over the full interval.

| Basis | Integrated squared error |
| --- | ---: |
| Legendre | 0.00225039843 |
| Non-orthogonal polynomial | 0.00225039843 |
| Chebyshev | 1.40091 × 10⁻⁸ |
| Bessel J₀ | 3.84208 × 10⁻⁵ |
| Bessel J₁ | 3.81949 × 10⁻⁵ |

Polynomial expansions use degree 10. Each Bessel series uses 20 positive roots.

[Editable Mathcad source](basis-expansion.xmcd)

## Reproduce the calculation

Run `python verify.py` with NumPy installed. The [verification script](verify.py) uses 64, 100 and 160 quadrature nodes. Each run returned **0.00225039843086** for the degree-10 Legendre projection. This checks the sensitivity of the reported integral to quadrature resolution.
