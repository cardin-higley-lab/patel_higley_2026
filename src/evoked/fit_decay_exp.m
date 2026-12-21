function fp = fit_decay_exp(tSeg, ySeg)
%FIT_DECAY_EXP  Least-squares fit y = A*exp(-(t - t(1))/tau) + C to one decay segment.
%
%   fp = fit_decay_exp(t, y)   t in s
%   fp = fit_decay_exp()       empty fit (fp.predict = [])
%

if nargin < 2 || isempty(tSeg) || isempty(ySeg)
    fp = struct('A',NaN,'tau',NaN,'C',NaN,'tPeak',NaN,'r2',NaN,'predict',[]);
    return;
end
tSeg = tSeg(:); ySeg = ySeg(:); tPk = tSeg(1); tau = tSeg - tPk;
C0 = min(ySeg); A0 = max(ySeg(1) - C0, eps);
thr = C0 + A0/exp(1); below = find(ySeg <= thr, 1, 'first');
if isempty(below) || below < 2, tau0 = max((tSeg(end)-tPk)/2, eps); else, tau0 = tau(below); end
obj = @(th) sum( (ySeg - (th(1)*exp(-tau/exp(th(2))) + th(3))).^2 );
th  = fminsearch(obj, [A0, log(max(tau0,eps)), C0], ...
        optimset('Display','off','TolX',1e-7,'TolFun',1e-10,'MaxFunEvals',4000,'MaxIter',4000));
A = th(1); tauHat = exp(th(2)); C = th(3);
yhat = A*exp(-tau/tauHat) + C; ssr = sum((ySeg - yhat).^2); sst = sum((ySeg - mean(ySeg)).^2);
fp = struct('A',A, 'tau',tauHat, 'C',C, 'tPeak',tPk, 'r2', 1 - ssr/max(sst,eps), ...
    'predict', @(tt) A*exp(-(tt - tPk)/tauHat) + C);
end
