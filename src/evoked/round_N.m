function n = round_N(N)
%ROUND_N  N used to back-calculate Pv: nearest integer, at least 1 (NaN stays NaN).
%
%   n = round_N(N)

n = N;
hi = N >= 1;
n(hi) = round(N(hi));
n(~hi & isfinite(N)) = 1;
n = max(n, 1);
n(~isfinite(N)) = NaN;
end
