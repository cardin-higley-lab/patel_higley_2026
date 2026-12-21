function S = pair_phi(out, ds, base, P)
%PAIR_PHI  phi correlation of release outcomes for each bouton pair.
%
%   S = pair_phi(out, ds, base, P)
%     out   pipeline struct: .session(i).failMat{b} ([pulse x train], 1 = failure, NaN =
%           missing), .pairsSame / .pairsDiff ([session b1 b2] rows), optional
%           .opt.MinPulsesForCorr
%     ds, base  kept-subset lookup (both boutons of a pair must be in ds)
%     P     axon_params().phi
%

V = ds_index(ds, base);
minN = P.minPulsesDefault;
if isfield(out, 'opt') && isfield(out.opt, 'MinPulsesForCorr') && ~isempty(out.opt.MinPulsesForCorr)
    minN = out.opt.MinPulsesForCorr;
end
kept = cell(1, numel(out.session));
for i = 1:numel(out.session)
    kept{i} = false(1, out.session(i).nBouton);
    for b = 1:out.session(i).nBouton, kept{i}(b) = ~isempty(ds_find_row(V, i, b)); end
end
S.within = local_set(out, local_pairs(out, 'pairsSame'), kept, minN);
S.across = local_set(out, local_pairs(out, 'pairsDiff'), kept, minN);
S.minPulses = minN;
end

function T = local_set(out, pairs, kept, minN)
s = []; p1 = []; p2 = []; ph = []; np = [];
for k = 1:size(pairs,1)
    i = pairs(k,1); b1 = pairs(k,2); b2 = pairs(k,3);
    if ~kept{i}(b1) || ~kept{i}(b2), continue; end
    [r, n] = local_phi(out.session(i).failMat{b1}, out.session(i).failMat{b2}, minN);
    if ~isfinite(r), continue; end
    s(end+1,1) = i; p1(end+1,1) = b1; p2(end+1,1) = b2; ph(end+1,1) = r; np(end+1,1) = n; %#ok<AGROW>
end
T = table(s, p1, p2, ph, np, 'VariableNames', {'session','b1','b2','phi','nPulses'});
end

function [r, n] = local_phi(m1, m2, minN)
r = NaN; n = 0;
if isempty(m1) || isempty(m2), return; end
nP = min(size(m1,1), size(m2,1)); nT = min(size(m1,2), size(m2,2));
A = m1(1:nP, 1:nT); B = m2(1:nP, 1:nT); mask = isfinite(A) & isfinite(B);
a = double(A(mask) == 1); b = double(B(mask) == 1); n = numel(a);
if n == 0, return; end
if std(a) > 0 && std(b) > 0 && n >= minN
    cc = corrcoef(a, b); r = cc(1,2);
end
end

function pr = local_pairs(out, f)
if isfield(out, f), pr = out.(f); else, pr = zeros(0,3); end
end
