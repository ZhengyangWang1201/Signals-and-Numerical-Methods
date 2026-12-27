f = @(x) 0.8*exp(-0.15*x).*sin(1.8*x) + 0.06*x;
h = 1;
x = 0:h:8;
y = f(x);

Iref = integral(f,0,8);
L = h*sum(y(1:end-1));
R = h*sum(y(2:end));
M = h*sum(f(x(1:end-1) + h/2));
T = trapz(x,y);
S = h/3*(y(1) + y(end) + 4*sum(y(2:2:8)) + 2*sum(y(3:2:7)));

I = [L; R; M; T; S];
results = table(["Left";"Right";"Midpoint";"Trapezoid";"Simpson"], ...
      I, abs(I-Iref), 'VariableNames', {'Method','Integral','AbsError'})
exact = imag(0.8*expm1((-0.15+1.8i)*8)/(-0.15+1.8i)) + 0.03*8^2;
assert(abs(Iref-exact)<1e-10 && abs(S-2.43101402439435)<1e-12)
assert(abs(T-(L+R)/2)<1e-12)
writetable(results,'comparison.csv')
