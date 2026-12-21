function B = estimate_cv2(R, S, P)
%ESTIMATE_CV2  N of one bouton from the CV^2 and failure rate of each pulse.
%
%   B = estimate_cv2(R, S, P)
%
%   R  evoked_read with P.read.cv
%   S  success_matrix of the same bouton
%
%   B fields: N, ok, failRate, CV2, Nhat (per pulse), meanAmp, overallFail.

amp = R.amp; pres = R.present; g = P.Ngrid;
solver = 'grid'; if isfield(P, 'cvSolver') && ~isempty(P.cvSolver), solver = lower(char(P.cvSolver)); end
if ~any(strcmp(solver, {'grid', 'analytic'}))
    error('estimate_cv2:solver', 'P.cvSolver must be ''grid'' or ''analytic''.');
end
amp(~S & pres) = 0;
noiseVar = var(amp(~S & pres), 0, 'omitnan');
if isempty(noiseVar) || isnan(noiseVar), noiseVar = 0; end

nP = R.nPulses;
meanAmp = nan(nP,1); signalVar = nan(nP,1); failRate = nan(nP,1);
for q = 1:nP
    use = pres(q,:); n = sum(use);
    if n == 0, continue; end
    failRate(q) = 1 - sum(S(q,use)) / n;
    v = amp(q,use); v = v(isfinite(v));
    if numel(v) >= P.cvMinTrials
        meanAmp(q) = mean(v); signalVar(q) = var(v,0) - noiseVar;
    end
end
overallFail = 1 - sum(S & pres, 'all') / max(sum(pres, 'all'), 1);

CV2  = 1 .* (signalVar ./ (meanAmp.^2));
Nhat = nan(nP,1);
if overallFail >= P.minFailRate
    for q = 1:nP
        cv2 = CV2(q); f = failRate(q); m = meanAmp(q);
        if ~(isfinite(cv2) && cv2 > 0 && isfinite(f) && f > 0 && f >= P.minFailRate && f < 1 && isfinite(m) && m > 0)
            continue;
        end
        if strcmp(solver, 'grid')
            [~, ib] = min((((g.*cv2) ./ (1 + g.*cv2)) .^ g - f).^2);
            Nhat(q) = g(ib);
        else
            Nhat(q) = local_exactN(cv2, f);
        end
    end
end

mask = isfinite(Nhat) & Nhat < g(end) - eps & Nhat > g(1) + eps & ismember((1:nP)', P.cvPulses(:));
B = struct('N', NaN, 'ok', false, 'Prnative', NaN, 'failRate', failRate, 'CV2', CV2, 'Nhat', Nhat, ...
    'meanAmp', meanAmp, 'overallFail', overallFail);
if any(mask)
    B.N  = mean(Nhat(mask));
    B.ok = true;
    B.Prnative = mean(1 ./ (1 + round_N(B.N) * ones(nnz(mask),1) .* CV2(mask)));
end
end

function N = local_exactN(cv2, pf)
% exact N of Pfail = (N*CV2/(1+N*CV2))^N, via the lower Lambert W branch (NaN if none)
c = cv2 * log(pf);
N = NaN;
if ~(c > -1 && c < 0), return; end
u = local_lambertWm1(c * exp(c));
q = exp(u - c);                                  % q = 1 - p (failure probability per site)
if q > 0 && q < 1, N = q / ((1 - q) * cv2); end
end

function w = local_lambertWm1(x)
% W_{-1}(x) for -1/e < x < 0 (w <= -1), by Halley's iteration; base MATLAB only
if x > -0.25
    L1 = log(-x); L2 = log(-L1);
    w = L1 - L2 + L2 / L1;                       % asymptotic start (x -> 0-)
else
    w = -1 - sqrt(max(0, 2 * (1 + exp(1) * x)));  % start near the branch point -1/e
end
for it = 1:100
    ew = exp(w); f = w * ew - x;
    d = ew * (w + 1) - (w + 2) * f / (2 * w + 2);
    if d == 0, break; end
    wn = w - f / d;
    if abs(wn - w) <= 1e-15 * abs(wn), w = wn; return; end
    w = wn;
end
end
