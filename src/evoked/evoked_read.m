function R = evoked_read(d, cfg, P)
%EVOKED_READ  Per-pulse, per-trial decay-corrected amplitude of one bouton's evoked responses.
%
%   R = evoked_read(dataset(i), P.read.cv, P)
%
%   d    one bouton (dataset row): traceRaw (raw F; .trace if empty), tTrace, Fs,
%        stimOnsets
%   cfg  one reader setting from evoked_params (.f0Mode .f0Win .peak .floor)
%
%   R fields: amp, peakVal, peakTime, present [nPulses x nTrials]; stim, trialId,
%   pulsePos (one per stimulus); trainOnsets, nTrials, nPulses, Fs.

fs = local_get(d, 'Fs', 283);
t  = double(local_get(d, 'tTrace', [])); t = t(:).';
F  = double(local_get(d, 'traceRaw', []));
if isempty(F), F = double(local_get(d, 'trace', [])); end
F  = F(:).';
nT = numel(F);
if isempty(t) || numel(t) ~= nT, t = (0:nT-1)/fs; end
t0 = t(1);

% ---- 1. trains ----
so   = local_get(d, 'stimOnsets', []);
stim = sort(double(so(:)).');
trialId = []; pulsePos = []; nTrials = 0; nPulses = 0; onsets = [];
if ~isempty(stim)
    newT     = [true, diff(stim) > P.gapThresh];
    trialId  = cumsum(newT);
    nTrials  = trialId(end);
    pulsePos = zeros(size(stim));
    for tr = 1:nTrials
        ix = find(trialId == tr); pulsePos(ix) = 1:numel(ix);
    end
    nPulses = max(pulsePos);
    onsets  = stim(newT);
end

% ---- 2. dF per trial ----
F0 = nan(1, nTrials);
for tr = 1:nTrials
    m = (t >= onsets(tr) - cfg.f0Win) & (t < onsets(tr));
    if any(m), F0(tr) = mean(F(m), 'omitnan'); end
end
divide = strcmpi(cfg.f0Mode, 'divide');
dff0 = nan(1, nT);
if nTrials > 0 && nT > 0
    sampleTrial = max(1, sum(t.' >= onsets, 2)).';      % trial of each sample (pre-first -> 1)
    F0samp = F0(sampleTrial);
    if divide
        dff0 = (F - F0samp) ./ F0samp;
        bad = F0 <= 0 | ~isfinite(F0);
        if any(bad), dff0(ismember(sampleTrial, find(bad))) = NaN; end
    else
        dff0 = F - F0samp;
    end
end

% ---- 3. peaks ----
PKV = nan(nPulses, nTrials); PKT = nan(nPulses, nTrials); PRESENT = false(nPulses, nTrials);
kPost = round(P.respPost * fs);
fixed = strcmpi(cfg.peak, 'fixed');
for k = 1:numel(stim)
    p = pulsePos(k); tr = trialId(k);
    c0 = round((stim(k) - t0)*fs) + 1;
    pw = c0:(c0+kPost); pw = pw(pw>=1 & pw<=nT);
    if isempty(pw), continue; end
    if fixed
        kPk = c0 + round(P.peakLag*fs);
        aw  = (kPk - round(P.peakAvg*fs)):(kPk + round(P.peakAvg*fs));
        aw  = aw(aw>=1 & aw<=nT);
        if isempty(aw), continue; end
        pv    = mean(dff0(aw));
        pkIdx = min(max(kPk,1),nT);
    else
        [pv, rel] = max(dff0(pw)); pkIdx = pw(rel);
    end
    PKV(p,tr) = pv; PKT(p,tr) = t(pkIdx); PRESENT(p,tr) = true;
end

% ---- 4. decay-corrected amplitude ----
amp = nan(nPulses, nTrials);
if nPulses == 0                    % no stimuli: nothing to fit
    R = struct('amp', amp, 'peakVal', PKV, 'peakTime', PKT, 'present', PRESENT, ...
        'stim', stim, 'trialId', trialId, 'pulsePos', pulsePos, 'trainOnsets', onsets, ...
        'nTrials', nTrials, 'nPulses', nPulses, 'Fs', fs, 'f0Mode', cfg.f0Mode, 'peak', cfg.peak);
    return
end
onsetByTrial = nan(nPulses, nTrials);
for k = 1:numel(stim), onsetByTrial(pulsePos(k), trialId(k)) = stim(k); end
onsetRel   = median(onsetByTrial - onsetByTrial(1, :), 2, 'omitnan');
dOn        = diff(onsetRel);
isRecovery = [false; dOn(:) > P.recoveryFactor * median(dOn, 'omitnan')];
for tr = 1:nTrials
    fitTr = repmat(fit_decay_exp(), nPulses, 1);
    for p = 1:nPulses-1
        if ~isfinite(PKT(p,tr)) || ~isfinite(onsetByTrial(p+1,tr)), continue; end
        m = t >= (PKT(p,tr) + 0) & t <= (onsetByTrial(p+1,tr) - P.fitGuard);
        if nnz(m) >= 4
            fitTr(p) = fit_decay_exp(t(m), dff0(m));
        end
    end
    for p = 1:nPulses
        if ~isfinite(PKV(p,tr)), continue; end
        if p == 1 || isRecovery(p) || isempty(fitTr(p-1).predict)
            base = 0;
        else
            base = fitTr(p-1).predict(PKT(p,tr));
        end
        if cfg.floor, base = max(base, 0); end
        amp(p,tr) = PKV(p,tr) - base;
    end
end

R = struct('amp', amp, 'peakVal', PKV, 'peakTime', PKT, 'present', PRESENT, ...
    'stim', stim, 'trialId', trialId, 'pulsePos', pulsePos, 'trainOnsets', onsets, ...
    'nTrials', nTrials, 'nPulses', nPulses, 'Fs', fs, 'f0Mode', cfg.f0Mode, 'peak', cfg.peak);
end

function v = local_get(s, f, d)
if isstruct(s) && isfield(s, f) && ~isempty(s.(f)), v = s.(f); else, v = d; end
end
