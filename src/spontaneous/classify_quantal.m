function Q = classify_quantal(trace, fs, ev, P)
%CLASSIFY_QUANTAL  Uni- vs multiquantal classification of one bouton's spontaneous events.
%
%   Q = classify_quantal(trace, fs, ev, P)
%
%   trace  the bouton's dF/F0 trace
%   ev     its events (detect_spontaneous_events),
%   P      spontaneous_params().
%
%   Q fields: classification, nEvents (positive amplitudes), N_best, q_fit
%   (in q_ref units), sigma_q, weights, m_quantal (mean number of quanta),
%   p_lrt, delta_BIC, q_ref (dF/F0), noise_std (dF/F0).

trace = trace(:);
smp   = vertcat(ev.sample);
amps  = vertcat(ev.peakAmp);
if isempty(ev), smp = []; amps = []; end

% ---- 1. noise SD from quiet samples ----
win   = round(P.quiet_ms / 1000 * fs);
quiet = true(numel(trace), 1);
for k = 1:numel(smp)
    quiet(max(1, smp(k) - win) : min(numel(trace), smp(k) + win)) = false;
end
if any(quiet), noise_std = std(trace(quiet)); else, noise_std = std(trace); end

% ---- 2. amplitudes in q_ref units ----
a_pos = amps(amps > 0);
q_ref = first_peak(a_pos);
a     = a_pos / q_ref;
sig_n = noise_std / q_ref;

Q = struct('classification', "Insufficient", 'nEvents', numel(a_pos), 'N_best', NaN, ...
    'q_fit', NaN, 'sigma_q', NaN, 'weights', NaN, 'm_quantal', NaN, 'p_lrt', NaN, ...
    'delta_BIC', NaN, 'q_ref', q_ref, 'noise_std', noise_std);
if numel(a) < P.min_events, return; end

% ---- 3. mixture fits, N = 1..maxN ----
n = numel(a);
BIC = zeros(1, P.maxN); logL = BIC;
fits = cell(1, P.maxN);
for N = 1:P.maxN
    [q, sq, w, pdf] = fit_mixture(a, sig_n, N, P.q_bounds);
    logL(N) = sum(log(pdf(a) + eps));
    BIC(N)  = -2*logL(N) + (2 + N) * log(n);
    fits{N} = struct('q', q, 'sq', sq, 'w', w);
end
[~, Nb] = min(BIC);
f = fits{Nb};
Q.N_best = Nb; Q.q_fit = f.q; Q.sigma_q = f.sq; Q.weights = f.w;
Q.m_quantal = sum((1:Nb) .* f.w);

% ---- 4. classification ----
if Nb == 1
    Q.classification = "Uniquantal"; Q.delta_BIC = 0;
else
    logL_1  = sum(log(normpdf(a, f.q, sqrt(sig_n^2 + f.sq^2)) + eps));
    Q.p_lrt = 1 - chi2cdf(-2 * (logL_1 - logL(Nb)), Nb - 1);
    Q.delta_BIC = (-2*logL_1 + 2 * log(n)) - BIC(Nb);
    if Q.p_lrt < P.lrt_alpha && Q.delta_BIC > P.dbic_min
        Q.classification = "Multiquantal";
    else
        Q.classification = "Uniquantal";
    end
end
end


function qref = first_peak(a)
if numel(a) < 10
    qref = median(a);
    return
end
edges = linspace(0, prctile(a, 99), 80);
c     = histcounts(a, edges);
ctr   = (edges(1:end-1) + edges(2:end)) / 2;
[~, locs] = findpeaks(smoothdata(c, 'gaussian', 5));
if isempty(locs), qref = median(a); else, qref = ctr(locs(1)); end
if isempty(qref) || ~(qref > 0), qref = 1; end
end


function [q, sigma_q, weights, pdf] = fit_mixture(amps, sigma_noise, N, q_bounds)
% Maximum-likelihood fit (fmincon)
amps = amps(:);
    function y = model(p, x)
        q_p = p(1); sq_p = abs(p(2)); w_p = abs(p(3:end)); w_p = w_p / sum(w_p);
        y = zeros(size(x));
        for nn = 1:N
            y = y + w_p(nn) * normpdf(x, nn * q_p, sqrt(sigma_noise^2 + nn * sq_p^2));
        end
    end
nll  = @(p) -sum(log(model(p, amps) + eps));
lb   = [q_bounds(1), 1e-4, zeros(1, N)];
ub   = [q_bounds(2), 2.0,  ones(1, N)];
opts = optimoptions('fmincon', 'Display', 'off', 'MaxFunctionEvaluations', 1e5);

q_seeds = unique(linspace(q_bounds(1), max(q_bounds(1), min(q_bounds(2), 1.6)), 5));
w_flat  = ones(1, N) / N;
w_half  = 0.5 .^ (1:N); w_half = w_half / sum(w_half);
sq0     = max(sigma_noise * 0.5, 0.05);

best_f = inf; best_p = [q_seeds(min(3, end)), sq0, w_flat];
for qq = q_seeds
    for wc = {w_flat, w_half}
        try
            [p, fv] = fmincon(nll, [qq, sq0, wc{1}], [], [], [], [], lb, ub, [], opts);
            if fv < best_f, best_f = fv; best_p = p; end
        catch
        end
    end
end
q       = best_p(1);
sigma_q = abs(best_p(2));
weights = abs(best_p(3:end)); weights = weights / sum(weights);
pdf     = @(x) model(best_p, x);
end
