# Identifying a third-order system

A synthetic plant is driven by a truncated square wave. The identification input includes periodic interference and spikes. Median filtering and a two-pass low-pass filter precede a least-squares fit. An independent 80 s sweep gives **0.04217%** range-normalized RMS error.

![Global score and sliding error](result.png)

**0.04217%** describes the complete 80 s record. The blue curve uses a different denominator in each two-second window. [Input, responses and sliding error](validation.png)

```math
G(s)=\frac{6s+18}{s^3+5s^2+11s+9},\qquad \omega(t)=0.2+0.3975t
```

Run [PR6_V2](PR6_V2.m) followed by [Plot_PR6](Plot_PR6.m) in MATLAB R2025b. The scripts check regression rank and model stability, generate training and chirp tables, and plot the results. The global error uses the full reference range. Sliding errors use two-second windows and omit the incomplete edges.

[Training responses](responses.png) · [Fitted coefficients and scores](parameters.csv)
