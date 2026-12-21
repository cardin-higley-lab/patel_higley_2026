function [B, E] = run_spontaneous_analysis(sessions, P, label)
%RUN_SPONTANEOUS_ANALYSIS  Event detection + quantal classification for every bouton of one dataset.
%
%   [B, E] = run_spontaneous_analysis(sessions, P, label)
%
%   sessions  cell array; sessions{s}.data is [samples x boutons] dF/F0,
%             sessions{s}.Fs the sampling rate, sessions{s}.mouse_ID the animal.
%   P         spontaneous_params()
%   label     condition name, used in messages and in the tables
%
%   Detection runs once per bouton; classification uses the same events.
%
%   B  one row per bouton: condition, session, roi, mouse, nEvents,
%      classification columns (classify_quantal), and per-bouton event
%      vectors as cells: sample, amp (peakAmp), amp_bl, tau, isi.
%   E  one row per event: condition, session, roi, mouse, sample, time, ISI,
%      amp, amp_bl, tau.
%

if nargin < 3, label = ""; end
label = string(label);
rows = {}; ev_rows = {};
for s = 1:numel(sessions)
    S = sessions{s};
    if ~isfield(S, 'data') || isempty(S.data), continue; end
    if isfield(S, 'Fs') && ~isempty(S.Fs), fs = S.Fs; else, fs = P.fs_default; end
    mouse = spont_mouse_id(local_getf(S, 'mouse_ID', []));
    for r = 1:size(S.data, 2)
        trace = double(S.data(:, r));
        if numel(trace) < 10 || all(isnan(trace))
            warning('%s session %d bouton %d: empty/too short, skipped.', label, s, r);
            continue
        end
        if any(isnan(trace))
            trace = fillmissing(trace, 'linear', 'EndValues', 'nearest');
        end
        try
            ev = detect_spontaneous_events(trace, fs, P);
        catch ME
            warning('%s session %d bouton %d: detection failed (%s), skipped.', label, s, r, ME.message);
            continue
        end
        Q = classify_quantal(trace, fs, ev, P);

        smp = local_col(ev, 'sample'); amp = local_col(ev, 'peakAmp');
        isi = local_col(ev, 'ISI');    abl = local_col(ev, 'amp_bl'); tau = local_col(ev, 'tau');
        tim = local_col(ev, 'time');
        rows(end+1, :) = {label, s, r, mouse, numel(amp), Q.classification, Q.nEvents, Q.N_best, ...
            Q.q_fit, Q.m_quantal, Q.p_lrt, Q.delta_BIC, smp, amp, abl, tau, reshape(isi(~isnan(isi)), [], 1)}; %#ok<AGROW>
        k = numel(amp);
        ev_rows(end+1, :) = {repmat(label, k, 1), repmat(s, k, 1), repmat(r, k, 1), ...
            repmat(mouse, k, 1), smp, tim, isi, amp, abl, tau}; %#ok<AGROW>
        fprintf('%s s%d r%d: %d events, %s\n', label, s, r, k, Q.classification);
    end
end

bVars = {'condition', 'session', 'roi', 'mouse', 'nEvents', 'classification', 'nPosEvents', ...
    'N_best', 'q_fit', 'm_quantal', 'p_lrt', 'delta_BIC', 'sample', 'amp', 'amp_bl', 'tau', 'isi'};
isCell = [false(1, 12), true(1, 5)];          % per-bouton event vectors stay cells
if isempty(rows), rows = cell(0, numel(bVars)); end
bcols = cell(1, numel(bVars));
for j = 1:numel(bVars)
    if isCell(j)
        bcols{j} = rows(:, j);
    elseif j == 1 || j == 4 || j == 6
        bcols{j} = string(rows(:, j));
    else
        bcols{j} = cell2mat([rows(:, j); {zeros(0, 1)}]);
    end
end
B = table(bcols{:}, 'VariableNames', bVars);
eVars = {'condition', 'session', 'roi', 'mouse', 'sample', 'time', 'ISI', 'amp', 'amp_bl', 'tau'};
cols = cell(1, numel(eVars));
for j = 1:numel(eVars)
    if isempty(ev_rows), cols{j} = zeros(0, 1); else, cols{j} = vertcat(ev_rows{:, j}); end
end
E = table(cols{:}, 'VariableNames', eVars);
end


function v = local_col(ev, f)
if isempty(ev), v = zeros(0, 1); return; end
v = double(vertcat(ev.(f)));
end

function v = local_getf(s, f, d)
if isstruct(s) && isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
