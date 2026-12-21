function P = axon_params()
%AXON_PARAMS  Parameters of the bouton-pair analyses and MICrONS metrics.
%
%   P = axon_params()
%

% ---------------- 3B: |dN|, |dPv| between bouton pairs ----------------
P.dNPv.method    = 'STP';  % N / Pv column of the Figure 2 estimate
P.dNPv.minTrains = 3;      % bouton needs >= this many trains in out.session(i).ampMat{b}
P.dNPv.nPerm     = 2000;   % within-FOV axon-label permutations for the p-value
P.dNPv.nBoot     = 2000;   % FOV-cluster bootstrap resamples for the CI of across - within
P.dNPv.seed      = 1;      % seed of the permutation stream

% ---------------- 3C: phi of release outcomes ----------------
P.phi.minPulsesDefault = 3;   % joint pulses needed when out.opt.MinPulsesForCorr is not set
P.phi.swarmHalfWidth   = 0.09; % deterministic swarm x layout (plot only)

% ---------------- 3D, 4D: amplitude noise correlation ----------------
P.nc.minEvents   = 20;     % joint events a pair needs
P.nc.cyclicShift = 1;      % trains: r_fast = r - r(train-shifted copy)
P.nc.fisherZ     = true;   % subtraction in Fisher-z space: tanh(atanh(r) - atanh(rCyc))
P.nc.minTrialsState = 3;   % events needed in BOTH states (pairs with fewer dropped)

% ---------------- 3F, 3G: MICrONS ----------------
P.em.unknownTypes   = ["unknown", "unclassified", "unc", ""];  % excluded from cell types
P.em.outlierMethod  = 'median';    % isoutlier method
end
