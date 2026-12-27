# Comparing five integration rules

On eight equal intervals, Simpson's rule gave **2.431014** against a reference of **2.385222**. It had the smallest absolute error of the five methods on this particular grid.

```math
I=\int_0^8(0.8e^{-0.15x}\sin(1.8x)+0.06x)\,dx
```

![Five estimates and their absolute errors](result.png)

[Integrand and nine sample points](quadrature.png) · The columns use the same method order as the CSV.

Run [compare_rules](compare_rules.m) in MATLAB R2025b. It checks the adaptive integral against an analytical antiderivative and verifies the trapezoid identity. [Compare all five results](comparison.csv).
