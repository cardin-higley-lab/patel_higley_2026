function [peakAmp, tauDecay, rsquare] = fit_exp_decay(signal, time)
%FIT_EXP_DECAY  Peak and single-exponential decay of a transient.
%
%   [peakAmp, tauDecay, rsquare] = fit_exp_decay(signal, time)
%
%   peakAmp   maximum of SIGNAL (no baseline subtraction)
%   tauDecay  decay time constant (ms) of y = a*exp(b*t) fitted from the peak
%             to the end of the window; tau = -1/b
%   rsquare   R^2 of that fit
%

signal = signal(:);
time   = time(:);
[peakAmp, peakIdx] = max(signal);
t = time(peakIdx:end) - time(peakIdx);
y = signal(peakIdx:end);
[tau_s, rsquare] = hybrid_exp_fit(t, y, peakAmp);
tauDecay = tau_s * 1000;
end


function [tau, rsquare] = hybrid_exp_fit(t, y, peakAmp)
a = NaN; b = NaN; tau = NaN; rsquare = 0;
if length(y) < 3, return; end

% --- seed: log-linear regression on positive samples ---
pos = y > 0;
if sum(pos) >= 3
    yp = y(pos); tp = t(pos); logy = log(yp);
    n_pos  = length(tp);
    sumT   = sum(tp);
    sumLY  = sum(logy);
    sumT2  = sum(tp.^2);
    sumTLY = sum(tp .* logy);
    denom  = n_pos * sumT2 - sumT^2;
    if denom > eps
        b = (n_pos * sumTLY - sumT * sumLY) / denom;
        a = exp((sumLY - b * sumT) / n_pos);
    end
end
if isnan(a) || isnan(b) || ~isfinite(a) || ~isfinite(b)
    a = max(peakAmp, eps);
    b = -1 / max(t(end), eps);
end

% --- Gauss-Newton refinement of y = a*exp(b*t) ---
lambda   = 1e-6;
prev_sse = Inf;
for it = 1:6
    ebt   = exp(b * t);
    resid = y - a * ebt;
    sse   = sum(resid.^2);
    if it > 1 && abs(prev_sse - sse) < 1e-4 * max(prev_sse, eps), break; end
    prev_sse = sse;

    J1 = ebt;
    J2 = a * t .* ebt;
    H11d = sum(J1.^2) * (1 + lambda);
    H22d = sum(J2.^2) * (1 + lambda);
    H12  = sum(J1 .* J2);
    g1   = sum(J1 .* resid);
    g2   = sum(J2 .* resid);
    det_H = H11d * H22d - H12^2;
    if abs(det_H) < eps, break; end
    a_new = a + ( H22d * g1 - H12  * g2) / det_H;
    b_new = b + (-H12  * g1 + H11d * g2) / det_H;
    if a_new <= 0 || ~isfinite(a_new) || ~isfinite(b_new), break; end
    if sum((y - a_new * exp(b_new * t)).^2) < sse
        a = a_new; b = b_new;
    else
        break;
    end
end

if b == 0, tau = Inf; else, tau = -1 / b; end
ss_res  = sum((y - a * exp(b * t)).^2);
ss_tot  = sum((y - mean(y)).^2);
rsquare = 1 - ss_res / max(ss_tot, eps);
end
