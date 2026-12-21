function Q = run_evoked_condition(ds, P, label)
%RUN_EVOKED_CONDITION  N and Pv of every kept bouton of one dataset, by the CV^2 and STP methods.
%
%   Q = run_evoked_condition(dataset, P, label)
%
%   Q fields (rows = dataset rows, columns = methods {'CV2','STP'}):
%     N    estimated N (not rounded)
%     ok   estimate valid (CV^2: >= 1 interior pulse; STP: N strictly inside the grid)
%     Pr   per-site Pv averaged over pulses, 1 - Pfail^(1/round_N(N))
%     failRate  {row} per-pulse failure rate
%     roiList, methods, label, cv (per-bouton estimate_cv2), stp (estimate_stp),
%     stpRoi (dataset rows of the STP table), readCV / readSTP / succ (inputs, by row)

nB = numel(ds);
if isfield(ds, 'kept'), roiList = find(logical([ds.kept])); else, roiList = 1:nB; end
g = P.Ngrid;

N = nan(nB, 2); Pr = nan(nB, 2); ok = false(nB, 2);
failRate = cell(nB, 1); readCV = cell(nB, 1); readSTP = cell(nB, 1); succ = cell(nB, 1);
cv = cell(nB, 1);

% ---------------- CV^2 ----------------
for r = roiList(:).'
    R = evoked_read(ds(r), P.read.cv, P);
    S = success_matrix(R, local_ts(ds(r)), P.failWin);
    B = estimate_cv2(R, S, P);
    cv{r} = B; readCV{r} = R; succ{r} = S;
    failRate{r} = B.failRate(:).';
    N(r,1) = B.N; ok(r,1) = B.ok; Pr(r,1) = B.Prnative;
    fprintf('%s ROI %d: CV2 N = %.2f\n', label, r, B.N);
end

% ---------------- STP ----------------
stpRoi = roiList(arrayfun(@(r) ~isempty(local_ts(ds(r))), roiList));
Rs = cell(1, numel(stpRoi)); Ss = cell(1, numel(stpRoi));
for j = 1:numel(stpRoi)
    r = stpRoi(j);
    Rs{j} = evoked_read(ds(r), P.read.stp, P);
    Ss{j} = success_matrix(Rs{j}, local_ts(ds(r)), P.failWin);
    readSTP{r} = Rs{j};
end
stp = estimate_stp(Rs, Ss, P);
for j = 1:numel(stpRoi)
    r = stpRoi(j);
    N(r,2)  = stp.N(j);
    ok(r,2) = isfinite(N(r,2)) && N(r,2) > g(1)+eps && N(r,2) < g(end)-eps;
    fp  = stp.failByPulse(j,:);
    prp = 1 - fp .^ (1/local_NforPr(N(r,2))); prp(fp == 0) = NaN;
    Pr(r,2) = mean(prp, 'omitnan');
end

% ---------------- uniform Pv for valid estimates ----------------
for j = 1:2
    for r = 1:nB
        if ~ok(r,j) || isempty(failRate{r}), continue; end
        pf = failRate{r}; pf(~isfinite(pf) | pf <= 0 | pf >= 1) = NaN;
        Pr(r,j) = mean(1 - pf .^ (1/round_N(N(r,j))), 'omitnan');
    end
end

Q = struct('label', string(label), 'methods', {{'CV2','STP'}}, 'N', N, 'Pr', Pr, 'ok', ok, ...
    'roiList', roiList, 'failRate', {failRate}, 'cv', {cv}, 'stp', stp, 'stpRoi', stpRoi, ...
    'readCV', {readCV}, 'readSTP', {readSTP}, 'succ', {succ});
end

function n = local_NforPr(N)
n = N; hi = N >= 1; n(hi) = round(N(hi)); n(~hi) = 1; n = max(n, 1);
end

function ts = local_ts(d)
ts = [];
if isfield(d, 'tsCurated') && ~isempty(d.tsCurated), ts = d.tsCurated; end
end
