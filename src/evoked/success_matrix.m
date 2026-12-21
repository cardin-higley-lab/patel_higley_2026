function S = success_matrix(R, ts, win)
%SUCCESS_MATRIX  [nPulses x nTrials] true where a curated event follows the pulse.
%
%   S = success_matrix(R, d.tsCurated, P.failWin)
%
%   R from evoked_read.
%

S = false(R.nPulses, R.nTrials);
ts = ts(:).';
if isempty(ts), return; end
for s = 1:numel(R.stim)
    q = R.pulsePos(s); tr = R.trialId(s);
    if q < 1 || q > size(S,1) || tr < 1 || tr > size(S,2), continue; end
    S(q,tr) = any(ts >= R.stim(s)+win(1) & ts <= R.stim(s)+win(2));
end
end
