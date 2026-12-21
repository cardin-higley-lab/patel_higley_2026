function P = evoked_params()
%EVOKED_PARAMS  Parameters of evoked amplitude extraction and N / Pv estimation.
%
%   P = evoked_params()

% ---------------- stimulus trains ----------------
P.gapThresh  = 1.5;      % stimuli further apart than this start a new train (trial)
P.respPost   = 0.050;    % per-pulse response window after onset
P.failWin    = [-0.030 0.050];   % a pulse is a SUCCESS if a curated event (tsCurated)
                                 % falls in [onset + failWin(1), onset + failWin(2)]

% ---------------- amplitude: decay-corrected, per trial ----------------
% amp(p) = peak(p) - baseline(p), where baseline(p) is the single-exponential
% decay of pulse p-1, fitted inside that trial and extrapolated to peak(p)'s time
% (0 for pulse 1 and for the recovery pulse).
P.read.cv    = struct('f0Mode','subtract', 'f0Win',0.500, 'peak','fixed', 'floor',false);
P.read.stp   = struct('f0Mode','divide',   'f0Win',0.200, 'peak','fixed', 'floor',true);
P.read.train = struct('f0Mode','subtract', 'f0Win',0.200, 'peak','max',   'floor',true);
P.read.range = struct('f0Mode','divide',   'f0Win',0.500, 'peak','max',   'floor',true);
P.peakLag    = 0.015;    % fixed read: latency after onset
P.peakAvg    = 0.006;    % fixed read: +/- averaging half-window
P.fitGuard   = 0.005;    % decay fit stops this long before the next onset
P.recoveryFactor = 3;    % a pulse after an interval > this x the train interval is a recovery pulse

% ---------------- N and Pv ----------------
P.Ngrid       = 0.5:0.25:20;   % N values tested
P.minFailRate = 0.04;    % CV^2: bouton needs >= this overall failure rate, and each pulse used
                         % needs a failure rate >= this; STP: both pulses of a pair need it
P.cvMinTrials = 5;       % CV^2: minimum trials at a pulse for mean / variance
P.cvPulses    = 1:11;    % CV^2: pulses whose N estimates are averaged
P.cvSolver    = 'grid';  % CV^2: 'grid' (P.Ngrid value of least squared Pfail error) | 'analytic' (exact Lambert-W solution; see estimate_cv2)
P.stpEdgePairs = 'keep'; % STP: 'keep' (pairs pinned to a grid end enter the bouton mean) | 'exclude' (left out, as CV^2 edge pulses are)
P.stpPairSelect = 'all';  % STP: pairs averaged per bouton: 'all' | 'pct' (STP contrast |A_b/A_a - 1| at or above the stpPairPct-th percentile) | 'max'
P.stpPairPct   = 90;      % STP: percentile for 'pct' (90 = the top ~10% of a bouton's pairs)

% Pv = 1 - Pfail^(1/N) with N rounded to the nearest integer (N < 1 -> 1).

P.stateMinBout = 2.0;    % a train in a locomotion bout at least this long is a clean L trial
P.stateGuard   = 1.0;    % a clean Q trial has no bout within this of the train window
P.statePre     = 0.05;   % train window = [first onset - statePre, last onset + statePost]
P.statePost    = 0.20;
P.rangePulses  = [1 11]; % pulses whose potency amplitudes are pooled for max / mean
P.rangeMinN    = 3;      % minimum success trials to score a bouton
end
