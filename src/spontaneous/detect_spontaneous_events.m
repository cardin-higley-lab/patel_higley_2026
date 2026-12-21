function [ev, info] = detect_spontaneous_events(trace, fs, P)
%DETECT_SPONTANEOUS_EVENTS  Detect spontaneous release events in one bouton's dF/F0 trace.
%
%   [ev, info] = detect_spontaneous_events(trace, fs, P)
%
%   trace  dF/F0 of one bouton (vector, no NaN), fs  sampling rate (Hz),
%   P      spontaneous_params().
%
%   ev    struct array, one element per event, in time order:
%           sample   sample index of the event (onset of the detection window)
%           time     sample / fs (s)
%           ISI      time since the previous merged candidate (s); NaN for the
%                    first candidate.
%           peakAmp  maximum dF/F0 in the fit window (stage 3)
%           tau      single-exponential decay tau of that window (ms)
%           amp_bl   peakAmp minus the fitted local baseline (stage 4);
%                    NaN if the baseline window was too short
%   info  .template (second-pass template), .tau_bouton (ms), .nCandidates
%         per method [C&B, peaks, CWT]

raw = trace(:);
z   = zscore(raw);
dt  = 1000 / fs;
L_rise  = round(P.rise_ms     / dt);
L_decay = round(P.decay_ms    / dt);
L_tmpl  = round(P.template_ms / dt);

% ---------------- 1. three detectors ----------------
[s_cb, template] = cb_two_pass(z, L_rise, L_decay, L_tmpl, P);
score_tmpl = template(:) / max(abs(template));
s_fp  = peaks_smoothed(z, fs, score_tmpl, P);
s_cwt = peaks_cwt(z, fs, score_tmpl, P);
info = struct('template', template, 'tau_bouton', NaN, ...
              'nCandidates', [numel(s_cb), numel(s_fp), numel(s_cwt)]);

% ---------------- 2. merge ----------------
ev = merge_candidates({s_cb, s_fp, s_cwt}, z, raw, fs, L_tmpl, P);
if isempty(ev), return; end

% ---------------- 3. exponential-decay filter ----------------
noise_sd = std(raw);
ev = decay_filter(ev, raw, fs, L_tmpl, noise_sd, P);
if isempty(ev), return; end

% ---------------- 4. local baseline / stacking correction ----------------
[ev, info.tau_bouton] = local_baseline(ev, raw, fs, noise_sd, P);
end


%% ======================= 1a. Clements & Bekkers =======================
function [samples, template] = cb_two_pass(z, L_rise, L_decay, L_tmpl, P)
t0 = kinetic_template(L_rise, L_decay, L_tmpl);
[s1, v1] = criterion_peaks(cb_criterion(z, t0), P.cb_threshold);
if isempty(s1), error('detect_spontaneous_events:noEvents', 'C&B first pass found no events.'); end
thr2 = prctile(v1, P.cb_pass2_prctile);

% second-pass template: median z-scored waveform of the first-pass events
wave = zeros(numel(s1), L_tmpl);
for i = 1:numel(s1)
    if s1(i) >= 1 && (s1(i) + L_tmpl - 1) <= length(z)
        wave(i, :) = z(s1(i) : s1(i) + L_tmpl - 1);
    end
end
valid = any(wave ~= 0, 2);
if any(valid)
    template = median(wave(valid, :), 1);
else
    template = mean(wave, 1);
end
template = template';

samples = criterion_peaks(cb_criterion(z, template), thr2);
if isempty(samples), error('detect_spontaneous_events:noEvents', 'C&B second pass found no events.'); end
end

function template = kinetic_template(rise_samples, decay_samples, total_length)
t        = (0:total_length-1)';
template = zeros(size(t));
t_pos    = t(t > 0);
if ~isempty(t_pos)
    template(t > 0) = (1 - exp(-t_pos / rise_samples)) .* exp(-t_pos / decay_samples);
end
if max(template) > 0
    template = template / max(template);
end
end

function dc = cb_criterion(data, template)
% Sliding optimal scale + offset of the template; criterion = scale / standard error.
N_data = length(data);
N_t    = length(template);
dc     = zeros(N_data, 1);
st     = sum(template);
st2    = sum(template.^2);
for i = 1:(N_data - N_t + 1)
    seg = data(i:i+N_t-1);
    sum_data = sum(seg);
    num = sum(template .* seg) - (st * sum_data / N_t);
    den = st2 - (st^2 / N_t);
    if abs(den) > eps, scale = num / den; else, scale = 0; end
    offset = (sum_data - scale * st) / N_t;
    sse = sum((seg - (scale * template + offset)).^2);
    se  = sqrt(sse / (N_t - 1));
    if se > 0
        dc(i) = scale / se;
    end
end
end

function [samples, values] = criterion_peaks(dc, threshold)
% One event per supra-threshold excursion of the criterion, at its largest |value|.
samples = zeros(0, 1); values = zeros(0, 1);
in_event = false; peak_value = 0; peak_idx = 0;
for i = 2:length(dc)
    v = dc(i);
    if ~in_event && v > threshold
        in_event = true; peak_value = v; peak_idx = i;
    elseif in_event
        if abs(v) > abs(peak_value)
            peak_value = v; peak_idx = i;
        end
        if v < threshold
            samples(end+1, 1) = peak_idx; values(end+1, 1) = peak_value; %#ok<AGROW>
            in_event = false;
        end
    end
end
if in_event && abs(peak_value) > abs(threshold)
    samples(end+1, 1) = peak_idx; values(end+1, 1) = peak_value;
end
end


%% ======================= 1b / 1c. peak detectors =======================
function s = peaks_smoothed(z, fs, tmpl, P)
w = max(3, round(fs * (P.fp_smooth_ms / 1000)));
if mod(w, 2) == 0, w = w + 1; end
[~, locs] = findpeaks(sgolayfilt(z, 2, w), 'MinPeakHeight', P.fp_threshold_sd * 1, ...
    'MinPeakDistance', 1);
s = template_scored(z, locs, tmpl, P.corr_threshold);
end

function s = peaks_cwt(z, fs, tmpl, P)
target_period_samples = round(P.decay_ms * fs / 1000);
try
    [wt, frequencies] = cwt(z, fs, 'amor');
    periods = 1 ./ frequencies;
    [~, best_scale] = min(abs(periods - target_period_samples/fs));
    c = abs(wt(best_scale, :));
    c = c(:);
    [~, locs] = findpeaks(c, 'MinPeakHeight', P.cwt_threshold * max(c), 'MinPeakDistance', 1);
catch ME
    warning('detect_spontaneous_events:cwt', 'CWT detection failed: %s. Skipping.', ME.message);
    s = [];
    return
end
s = template_scored(z, locs, tmpl, P.corr_threshold);
end

function s = template_scored(z, locs, tmpl, thr)
% Keep candidates whose template-length window correlates with the template.
s = [];
if isempty(locs), return; end
n  = length(tmpl);
tc = tmpl - mean(tmpl);
for i = 1:length(locs)
    a = locs(i); b = a + n - 1;
    if a < 1 || b > length(z), continue; end
    cc = z(a:b) - mean(z(a:b));
    denom = norm(cc) * norm(tc);
    if denom < eps, continue; end
    if dot(cc, tc) / denom >= thr
        s(end+1) = locs(i); %#ok<AGROW>
    end
end
end


%% ======================= 2. merge =======================
function ev = merge_candidates(sets, z, raw, fs, L_tmpl, P)
win = max(1, round((P.merge_ms / 1000) * fs));
cand = [];
for m = 1:numel(sets)
    s = sets{m}(:);
    if isempty(s), continue; end
    cand = [cand; s]; %#ok<AGROW>
end
ev = struct('sample', {}, 'time', {}, 'ISI', {}, 'peakAmp', {}, 'tau', {}, 'amp_bl', {});
if isempty(cand), return; end
cand = sort(cand);

used = false(size(cand));
for i = 1:length(cand)
    if used(i), continue; end
    grp = find(abs(cand - cand(i)) <= win & ~used);
    used(grp) = true;
    zmax = arrayfun(@(s) window_max(z, s, L_tmpl), cand(grp));
    [~, best] = max(zmax);
    s0 = cand(grp(best));
    if s0 < 1 || (s0 + L_tmpl) > length(raw), continue; end
    ev(end+1) = struct('sample', s0, 'time', s0 / fs, 'ISI', NaN, ...
                       'peakAmp', NaN, 'tau', NaN, 'amp_bl', NaN); %#ok<AGROW>
end
[~, o] = sort([ev.time]);
ev = ev(o);
for i = 2:numel(ev)
    ev(i).ISI = ev(i).time - ev(i-1).time;
end
end


function v = window_max(z, s, n)
v = max(z(max(1, s) : min(length(z), s + n - 1)));
if isempty(v), v = 0; end
end


%% ======================= 3. exponential-decay filter =======================
function ev = decay_filter(ev, raw, fs, L_tmpl, noise_sd, P)
n    = numel(ev);
smp  = vertcat(ev.sample);
nxt  = [smp(2:end); Inf];
keep = true(n, 1);
for i = 1:n
    s0 = ev(i).sample - 1;
    if s0 < 1, keep(i) = false; continue; end
    % fit window: template length, cut 2 samples before the next candidate
    s1 = min([s0 + L_tmpl + 1, nxt(i) - 2, length(raw)]);
    if (s1 - s0) < 5, keep(i) = false; continue; end

    wv = raw(s0:s1);
    [~, k] = max(wv);
    if k > 1
        jump = wv(k) - wv(k - 1);
    else
        jump = wv(k) - mean(wv(1:min(3, length(wv))));
    end
    sharp = jump / max(noise_sd, eps);
    try
        [pk, tau, r2] = fit_exp_decay(wv', (0:length(wv)-1) / fs);
    catch
        keep(i) = false; continue;
    end
    ev(i).peakAmp = pk;
    ev(i).tau     = tau;
    fit_ok = (tau > P.tau_ok_ms(1)) && (tau < P.tau_ok_ms(2)) && (r2 >= P.r2_min);
    if ~(fit_ok || sharp >= P.onset_min_sd)
        keep(i) = false;
    end
end
ev = ev(keep);
end


%% ======================= 4. local baseline =======================
function [ev, tau_b] = local_baseline(ev, raw, fs, noise_sd, P)
pre    = max(1, round(P.base_pre_ms    * fs / 1000));
search = max(1, round(P.base_search_ms * fs / 1000));
tau_b  = bouton_tau(ev, raw, fs, pre, P);
n_fit  = max(5, round(P.base_fit_tau * tau_b * fs / 1000));

for i = 1:numel(ev)
    on = ev(i).sample;
    a  = max(1, on - pre);
    b  = min(length(raw), on + n_fit);
    if (b - a) < 5, continue; end
    seg   = raw(a:b);
    guess = on - a + 1;
    base0 = median(seg(1:max(1, min(numel(seg), pre))));
    snr   = (max(seg) - base0) / max(noise_sd, eps);
    frac  = (snr - P.base_snr_pin) / max(P.base_snr_full - P.base_snr_pin, eps);
    frac  = min(max(frac, 0), 1);
    r     = round(search * frac);
    lo = max(2, guess - r);
    hi = min(numel(seg) - 2, guess + r);
    if hi < lo, lo = guess; hi = guess; end
    lo = max(1, min(lo, numel(seg)));
    hi = max(1, min(hi, numel(seg)));
    offset = template_offset_fit(seg, fs, tau_b, P.rise_ms, lo, hi, guess, P.base_penalty);
    ev(i).amp_bl = ev(i).peakAmp - offset;
end
end

function tau_b = bouton_tau(ev, raw, fs, pre, P)
tau_b = NaN;
lo = P.tau_prior(1) * P.decay_ms;
hi = P.tau_prior(2) * P.decay_ms;
amp = vertcat(ev.peakAmp);
ok  = isfinite(amp);
if any(ok)
    big = ok & (amp >= prctile(amp(ok), P.tau_hi_prctile));
    if sum(big) < P.tau_min_events, big = ok; end
    post = round(4 * P.decay_ms * fs / 1000);
    idx = find(big);
    stack = [];
    for h = 1:numel(idx)
        on = ev(idx(h)).sample;
        a = on - pre; b = on + post;
        if a < 1 || b > length(raw), continue; end
        w  = raw(a:b);
        sc = max(abs(w)); if sc <= 0, continue; end
        stack(end+1, :) = w(:)' / sc; %#ok<AGROW>
    end
    if ~isempty(stack)
        rep = median(stack, 1, 'omitnan')';
        p0  = pre + 1;
        t_lo = p0 + round(0.70 * (numel(rep) - p0));
        t_lo = min(max(t_lo, p0 + 1), numel(rep));
        rep  = rep - median(rep(t_lo:end), 'omitnan');
        try
            [~, t_avg] = fit_exp_decay(rep, (0:numel(rep)-1)' / fs);
            if isfinite(t_avg) && t_avg >= lo && t_avg <= hi
                tau_b = t_avg;
            end
        catch
        end
    end
end
if ~isfinite(tau_b)
    t_each = vertcat(ev.tau);
    in_band = isfinite(t_each) & t_each >= lo & t_each <= hi;
    if any(in_band)
        tau_b = median(t_each(in_band));
    else
        tau_b = P.decay_ms;
    end
end
end

function offset = template_offset_fit(seg, fs, tau_decay_ms, tau_rise_ms, p_lo, p_hi, onset_guess, onset_penalty)
seg = seg(:);
L   = numel(seg);
td  = max(tau_decay_ms / 1000, eps);
tr  = max(tau_rise_ms  / 1000, eps);
tp    = tr * log((td + tr) / tr);
kpeak = (1 - exp(-tp/tr)) * exp(-tp/td);
if ~(kpeak > 0), kpeak = 1; end

cand = p_lo:p_hi;
sse  = inf(numel(cand), 1);
pen  = inf(numel(cand), 1);
Cc   = nan(numel(cand), 1);
for ii = 1:numel(cand)
    [~, Cc(ii), sse(ii)] = fit_one(cand(ii));
    pen(ii) = sse(ii) * (1 + onset_penalty * (cand(ii) - onset_guess)^2);
end
[~, bi] = min(pen);
offset = Cc(bi);

if bi > 1 && bi < numel(cand)
    s1 = pen(bi-1); s2 = pen(bi); s3 = pen(bi+1);
    den = s1 - 2*s2 + s3;
    if den > 0
        delta = 0.5 * (s1 - s3) / den;
        delta = max(-1, min(1, delta));
        [A2, c2] = fit_one(cand(bi) + delta);
        if isfinite(A2)
            offset = c2;
        end
    end
end

    function [A, c, e] = fit_one(p)
        t_rel  = ((1:L)' - p) / fs;
        g      = zeros(L, 1);
        pos    = t_rel >= 0;
        g(pos) = (1 - exp(-t_rel(pos)/tr)) .* exp(-t_rel(pos)/td);
        g      = g / kpeak;
        X   = [g, ones(L,1)];
        XtX = X' * X;
        if rcond(XtX) < 1e-12
            A = NaN; c = NaN; e = Inf; return
        end
        coef = XtX \ (X' * seg);
        A = coef(1); c = coef(2);
        if A < 0
            A = 0; c = mean(seg);
        end
        e = sum((seg - (A*g + c)).^2);
    end
end
