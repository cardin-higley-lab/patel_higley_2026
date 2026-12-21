function T = estimate_stp(Rs, Ss, P)
%ESTIMATE_STP  N per bouton from the coupling of short-term plasticity and failure rate.
%
%   T = estimate_stp(Rs, Ss, P)
%
%   Rs, Ss  cell arrays (one per bouton) of evoked_read and success_matrix outputs.
%
%   T fields (rows = boutons, in input order): N, ampIncl, normIncl, failByPulse,
%   Npair [boutons x pairs] (every fitted pair, edge values included), pairUsed (the
%   pairs averaged into N), pairMetric (STP contrast of each pair), pairList.

n = numel(Rs);
ampC = cell(1, n); failC = cell(1, n); nPer = zeros(1, n);
for j = 1:n
    R = Rs{j}; S = Ss{j}; pres = R.present;
    nP = size(R.amp, 1);
    a = nan(nP,1); f = nan(nP,1);
    for q = 1:nP
        use = pres(q,:); den = sum(use);
        if den == 0, continue; end
        f(q) = 1 - sum(S(q,use)) / den;
        v = R.amp(q,use); v = v(isfinite(v));
        if ~isempty(v), a(q) = mean(v); end
    end
    ampC{j} = a; failC{j} = f; nPer(j) = nP;
end
nPulses = max([nPer, 1]);

normIncl = nan(n, nPulses); failB = nan(n, nPulses); ampIncl = nan(n, nPulses);
for j = 1:n
    a = ampC{j}; nP = numel(a);
    failB(j,1:nP) = failC{j}; ampIncl(j,1:nP) = a;
    if isfinite(a(1)) && a(1) > 0, normIncl(j,1:nP) = a / a(1); end
end

g = P.Ngrid(:).';
pairList = nchoosek(1:nPulses, 2);
Npair = nan(n, size(pairList,1)); pairMetric = nan(n, size(pairList,1));
for j = 1:n
    for pk = 1:size(pairList,1)
        a = pairList(pk,1); b = pairList(pk,2);
        if ~(failB(j,a) >= P.minFailRate && failB(j,b) >= P.minFailRate), continue; end
        aRef = normIncl(j,a);
        if ~(isfinite(aRef) && aRef > 0), continue; end
        pairMetric(j,pk) = abs(normIncl(j,b) ./ aRef - 1);        % STP contrast, for selection
        implied = (1 - failB(j,b)' .^ (1 ./ g)) ./ (1 - failB(j,a) .^ (1 ./ g));
        sse = (normIncl(j,b) ./ aRef ./ implied - 1).^2;
        if all(~isfinite(sse)), continue; end
        [~, ib] = min(sse);
        Npair(j,pk) = g(ib);
    end
end
edgeRule = 'keep';
if isfield(P, 'stpEdgePairs') && ~isempty(P.stpEdgePairs), edgeRule = lower(char(P.stpEdgePairs)); end
used = isfinite(Npair);
switch edgeRule
    case 'keep'
    case 'exclude', used = used & Npair > g(1) + eps & Npair < g(end) - eps;
    otherwise, error('estimate_stp:edge', 'P.stpEdgePairs must be ''keep'' or ''exclude''.');
end
sel = 'all'; pct = 90;
if isfield(P, 'stpPairSelect') && ~isempty(P.stpPairSelect), sel = lower(char(P.stpPairSelect)); end
if isfield(P, 'stpPairPct') && ~isempty(P.stpPairPct), pct = P.stpPairPct; end
used = used & local_select(pairMetric, used, sel, pct);
N = nan(n, 1);
for j = 1:n
    v = Npair(j, used(j,:));
    if ~isempty(v), N(j) = mean(v); end
end
T = struct('N', N, 'ampIncl', ampIncl, 'normIncl', normIncl, 'failByPulse', failB, ...
    'Npair', Npair, 'pairUsed', used, 'pairMetric', pairMetric, 'pairList', pairList);
end

function keep = local_select(metric, used, mode, pct)
% pairs kept by the STP-contrast selection (as plotSTPFailureCouplingN local_selectPairs)
keep = true(size(metric));
if strcmp(mode, 'all'), return; end
m = metric; m(~used) = NaN;
for i = 1:size(m, 1)
    v = m(i,:); good = isfinite(v);
    if ~any(good), keep(i,:) = false; continue; end
    switch mode
        case 'max'
            [~, k] = max(v);
            keep(i,:) = false; keep(i,k) = true;
        case 'pct'
            thr = local_pct(sort(v(good)), pct/100);
            keep(i,:) = good & v >= thr;
        otherwise
            error('estimate_stp:select', 'P.stpPairSelect must be ''all'', ''pct'' or ''max''.');
    end
end
end

function v = local_pct(xsorted, pp)
n = numel(xsorted);
if n == 1, v = xsorted(1); return; end
pos = (0.5:1:(n-0.5)) / n;
v = interp1(pos, xsorted, pp, 'linear', 'extrap');
end
