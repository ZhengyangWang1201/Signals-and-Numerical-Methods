% MEO PR6, variant 2. MATLAB R2025b, base MATLAB only.
clearvars
root=fileparts(mfilename('fullpath'));
h=.005; w0=pi/4; wc=6; t=(0:h:40)'; m=1:2:19;
u=4/pi*sum(sin(w0*t*m)./m,2);
truth=[5 11 9 6 18]; y=response(truth,u,h);
noise=.1*sum(sin(t*w0*[20 40 80]),2);
spikes=double(mod((0:numel(t)-1)',round(1/h))==0 & t>0);
raw=y+noise+spikes;
med=movmedian(raw,5);
% Each pass uses the same second-order section. Reverse pass cancels phase.
g=tan(wc*h/2); d=1+sqrt(2)*g+g^2;
B=g^2*[1 2 1]/d; A=[1 2*(g^2-1)/d (1-sqrt(2)*g+g^2)/d];
lp=@(x) twopass(x,B,A,400);
clean=lp(med); x=lp(u);
% Rising transition at 16 s. Interpolate 28.3% and 63.2% crossings.
pre=t>=15 & t<15.8; post=t>=19 & t<19.8;
yl=mean(clean(pre)); yh=mean(clean(post)); gain=(yh-yl)/(mean(u(post))-mean(u(pre)));
z=(clean-yl)/(yh-yl);
for j=1:2
 q=[.283 1-exp(-1)];k=find(t>=16 & z>=q(j),1);
 tc(j)=t(k-1)-16+h*(q(j)-z(k-1))/(z(k)-z(k-1));
end
Tf=(tc(2)-tc(1))/(1+log(1-.283)); delay=tc(2)-Tf;
assert(Tf>0 && delay>=0)
ud=interp1(t,u,t-delay,'linear',0);alpha=exp(-h/Tf);
first=filter([0 gain*(1-alpha)],[1 -alpha],ud);
% Smooth both regression inputs with the same Gaussian, then central differences.
r=(-200:200)'*h;G=exp(-.5*(r/.18).^2);G=G/sum(G);
v=conv(clean,G,'same');w=conv(x,G,'same');k=find(t>=3 & t<=37);
D1=@(f)(f(k+1)-f(k-1))/(2*h);
D2=@(f)(f(k+1)-2*f(k)+f(k-1))/h^2;
D3=@(f)(f(k+2)-2*f(k+1)+2*f(k-1)-f(k-2))/(2*h^3);
Phi=[-D2(v) -D1(v) -v(k) D1(w) w(k)];target=D3(v);
theta=(Phi\target)'; assert(rank(Phi)==5 && all(real(roots([1 theta(1:3)]))<0))
[Q,R]=qr(Phi,0);
writematrix([R Q'*target],fullfile(root,'qr.csv'))
ls=response(theta,u,h);
score=@(a,b) 100*sqrt(mean((a-b).^2))/(max(a)-min(a));
train=[score(y,first) score(y,ls)];
% Independent chirp, angular frequency in rad/s. Full two-second windows only.
ts=(0:h:80)'; rate=(32-.2)/80;omega=.2+rate*ts;
probe=sin(.2*ts+.5*rate*ts.^2);
ref=response(truth,probe,h);est=response(theta,probe,h);
win=round(1/h);delta=est-ref;
sliding=100*sqrt(movmean(delta.^2,[win win]))./(movmax(ref,[win win])-movmin(ref,[win win]));
sliding([1:win end-win+1:end])=NaN;
cut=fzero(@(f) abs(polyval([6 18],1i*f)/polyval([1 5 11 9],1i*f))-sqrt(2),[0 10]);
valid=t>=2 & t<=38;
rmsNoise=sqrt(mean(([raw(valid) med(valid) clean(valid)]-y(valid)).^2));
format long g
disp('B, A');disp(B);disp(A);disp('levels, gain, crossings, Tf, delay');disp([yl yh gain tc Tf delay]);
disp('theta');disp(theta);disp('RMS');disp(rmsNoise);disp('train errors, chirp error, cutoff, condition');disp([train score(ref,est) cut cond(Phi)]);
for f=[1 3 8 15 25 31]
 [~,j]=min(abs(omega-f));fprintf('w=%.1f: %.6f percent\n',omega(j),sliding(j))
end
writetable(array2table([t u y raw med clean first ls],'VariableNames',{'t','u','y','raw','median','filtered','fopdt','ls'}),fullfile(root,'training.csv'))
writetable(array2table([ts omega probe ref est sliding],'VariableNames',{'t','omega','probe','reference','LS','NRMSE_percent'}),fullfile(root,'chirp.csv'))
writematrix([theta gain Tf delay train],fullfile(root,'parameters.csv'))
function y=response(p,u,h)
% Zero-order hold via the exponential of the augmented state matrix.
F=[0 1 0;0 0 1;-fliplr(p(1:3))];C=[p(5) p(4) 0];
E=expm([F [0;0;1];zeros(1,4)]*h);s=zeros(3,1);y=zeros(size(u));
for n=1:length(u)
 y(n)=C*s;s=E(1:3,:)*[s;u(n)];
end
end

function z=twopass(x,B,A,n)
p=[flipud(x(2:n+1));x;flipud(x(end-n:end-1))];
p=flipud(filter(B,A,flipud(filter(B,A,p))));
z=p(n+1:end-n);
end
