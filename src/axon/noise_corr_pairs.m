function T = noise_corr_pairs(out, ds, base, P)
%NOISE_CORR_PAIRS  Trial-to-trial amplitude (noise) correlation of bouton pairs.
%
%   T = noise_corr_pairs(out, ds, base, P)
%     out   pipeline struct: .session(i).ampMat{b} (per-stimulus amplitude, [pulse x train]),
%           .failMat{b} (sets the grid shape), .nBouton, .pairsSame / .pairsDiff
%     ds    dataset rows: .stimOnsets (s, pulse-major over trains) and .boutTimes
%           ([on off] s) give each stimulus's state; base: row lookup (see ds_index)
%     P     axon_params().nc
%
%   T: one row per kept pair (pairsSame first, then pairsDiff):
%     session, b1, b2, set ("within"/"across"), r, rRun, rRest, n, nRun, nRest, rRaw, rCyc
%

V = ds_index(ds, base);
nS = numel(out.session); grid = cell(1, nS);
maxP = [];
if isfield(out, 'maxPulses') && ~isempty(out.maxPulses), maxP = out.maxPulses(1); end
for i = 1:nS
    refSize = local_refGrid(out.session(i));
    grid{i} = cell(1, out.session(i).nBouton);
    for b = 1:out.session(i).nBouton
        grid{i}{b} = local_grid(out, V, i, b, refSize, maxP);
    end
end
T = [local_set(grid, local_pairs(out, 'pairsSame'), "within", P); ...
     local_set(grid, local_pairs(out, 'pairsDiff'), "across", P)];
end

% ---------------------------------------------------------------------------
function T = local_set(grid, pairs, setName, P)
C = cell(size(pairs,1), 1);
for k = 1:size(pairs,1)
    i = pairs(k,1); b1 = pairs(k,2); b2 = pairs(k,3);
    g1 = grid{i}{b1}; g2 = grid{i}{b2};
    if ~g1.ok || ~g2.ok, continue; end
    Q = local_pair(g1, g2, P);
    if Q.n < P.minEvents || ~isfinite(Q.r), continue; end
    C{k} = {i, b1, b2, setName, Q.r, Q.rRun, Q.rRest, Q.n, Q.nRun, Q.nRest, Q.rRaw, Q.rCyc};
end
C = vertcat(C{~cellfun(@isempty, C)});
names = {'session','b1','b2','set','r','rRun','rRest','n','nRun','nRest','rRaw','rCyc'};
if isempty(C)
    T = table(zeros(0,1), zeros(0,1), zeros(0,1), strings(0,1), zeros(0,1), zeros(0,1), ...
        zeros(0,1), zeros(0,1), zeros(0,1), zeros(0,1), zeros(0,1), zeros(0,1), 'VariableNames', names);
    return;
end
cols = cell(1, numel(names));
for j = 1:numel(names)
    if j == 4, cols{j} = string(C(:,j)); else, cols{j} = cell2mat(C(:,j)); end
end
T = table(cols{:}, 'VariableNames', names);
end

function Q = local_pair(g1, g2, P)
Q = struct('r',NaN, 'rRun',NaN, 'rRest',NaN, 'n',0, 'nRun',0, 'nRest',0, 'rRaw',NaN, 'rCyc',NaN);
am1 = g1.am; am2 = g2.am; run = g1.run;
if ~isequal(size(am1), size(am2))
    nP = min(size(am1,1), size(am2,1)); nT = min(size(am1,2), size(am2,2));
    am1 = am1(1:nP, 1:nT); am2 = am2(1:nP, 1:nT);
    if ~isempty(run), run = run(1:nP, 1:nT); end
end
pulseGrid = true(size(am1));
use = isfinite(am1) & isfinite(am2);
if isempty(run) || ~any(run(:)), run = false(size(am1)); end
k = P.cyclicShift;

[Q.r, Q.n] = local_corr(local_resid(am1, use), local_resid(am2, use));
if Q.n >= P.minEvents && isfinite(Q.r)
    am2s = circshift(am2, k, 2);                        % whole-train rotation
    Q.rCyc = local_corrUse(am1, am2s, pulseGrid);
end
uR = use & run; uQ = use & ~run;
[Q.rRun,  Q.nRun]  = local_corr(local_resid(am1, uR), local_resid(am2, uR));
[Q.rRest, Q.nRest] = local_corr(local_resid(am1, uQ), local_resid(am2, uQ));

cRun  = local_corrUse(am1, local_shiftWithin(am2,  run, k), pulseGrid &  run);
cRest = local_corrUse(am1, local_shiftWithin(am2, ~run, k), pulseGrid & ~run);
Q.rRaw  = Q.r;
Q.r     = local_cycSub(Q.r,     Q.rCyc, P.fisherZ);
Q.rRun  = local_cycSub(Q.rRun,  cRun,   P.fisherZ);
Q.rRest = local_cycSub(Q.rRest, cRest,  P.fisherZ);
end

function r = local_corrUse(am1, am2s, baseUse)
useS = baseUse & isfinite(am1) & isfinite(am2s);
r = local_corr(local_resid(am1, useS), local_resid(am2s, useS));
end

function R = local_resid(am, use)
% per pulse position: centre over the used trains, z-score (flat row -> NaN)
R = nan(size(am));
for p = 1:size(am,1)
    u = use(p,:); if ~any(u), continue; end
    y = am(p,u) - mean(am(p,u));
    s = std(y); if s > 0, y = y / s; else, y = nan(size(y)); end
    R(p,u) = y;
end
end

function [r, n] = local_corr(R1, R2)
u = []; v = [];
for p = 1:size(R1,1)
    j = isfinite(R1(p,:)) & isfinite(R2(p,:));
    if ~any(j), continue; end
    u = [u R1(p,j)]; v = [v R2(p,j)]; %#ok<AGROW>
end
n = numel(u); r = NaN;
if n >= 2 && std(u) > 0 && std(v) > 0, cc = corrcoef(u, v); r = cc(1,2); end
end

function am2s = local_shiftWithin(am2, mask, k)
am2s = am2;
for p = 1:size(am2,1)
    cols = find(mask(p,:));
    if numel(cols) >= 2, am2s(p,cols) = circshift(am2(p,cols), k, 2); end
end
end

function r = local_cycSub(raw, cyc, useZ)
if ~isfinite(raw), r = NaN; return; end
if ~isfinite(cyc), r = raw; return; end
if useZ
    zc = @(x) atanh(min(max(x, -0.999999), 0.999999));
    r = tanh(zc(raw) - zc(cyc));
else
    r = raw - cyc;
end
end

% ---------------------------------------------------------------------------
function g = local_grid(out, V, i, b, refSize, maxP)
% amplitude grid [pulse x train], stimulus times and locomotion mask of one bouton
g = struct('ok', false, 'am', [], 'run', []);
S = out.session(i);
if ~isfield(S, 'ampMat') || b > numel(S.ampMat), return; end
am = S.ampMat{b};
fm = []; if isfield(S, 'failMat') && b <= numel(S.failMat), fm = S.failMat{b}; end
if isempty(am), return; end
szRef = [];
if ~isempty(fm), szRef = size(fm); elseif ~isempty(refSize), szRef = refSize; end
got = false;
if ~isempty(szRef) && numel(am) == prod(szRef), am = reshape(am, szRef); got = true; end
if ~got && ~isempty(maxP) && isscalar(maxP) && maxP >= 1 && mod(numel(am), maxP) == 0
    am = reshape(am, [maxP, numel(am)/maxP]); got = true;
end
if ~got && ismatrix(am) && min(size(am)) > 1, got = true; end
if ~got, return; end
if size(am,1) < 1 || size(am,2) < 1, return; end
run = false(size(am));
r = ds_find_row(V, i, b);
if ~isempty(r) && numel(V.ds(r).stimOnsets) >= numel(am)
    so = V.ds(r).stimOnsets(:); tm = reshape(so(1:numel(am)), size(am));
    bt = []; if isfield(V.ds(r), 'boutTimes'), bt = V.ds(r).boutTimes; end
    if ~isempty(bt) && size(bt,2) >= 2
        for q = 1:size(bt,1), run = run | (tm >= bt(q,1) & tm <= bt(q,2)); end
    end
end
g.ok = true; g.am = am; g.run = run;
end

function sz = local_refGrid(S)
sz = [];
if isfield(S, 'failMat')
    for b = 1:numel(S.failMat), if ~isempty(S.failMat{b}), sz = size(S.failMat{b}); return; end, end
end
if isfield(S, 'ampMat')
    for b = 1:numel(S.ampMat)
        a = S.ampMat{b}; if ~isempty(a) && ismatrix(a) && min(size(a)) > 1, sz = size(a); return; end
    end
end
end

function pr = local_pairs(out, f)
if isfield(out, f), pr = out.(f); else, pr = zeros(0,3); end
end
