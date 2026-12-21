function P = spontaneous_params()
%SPONTANEOUS_PARAMS  Parameters of spontaneous event detection and quantal classification.
%
%   P = spontaneous_params()
%
%   Times are in ms unless the name says otherwise. Detection works on one bouton's
%   dF/F0 trace; amplitudes are always read from the dF/F0 trace, the z-scored
%   copy is used only to find events.
%

% ---------------- kinetic template ----------------
P.rise_ms      = 2;      % template rise time constant
P.decay_ms     = 30;     % template decay time constant (also the expected indicator decay)
P.template_ms  = 70;     % template length

% ---------------- detection method 1: Clements & Bekkers scaled template ----------------
P.cb_threshold     = 2.5;   % first pass: detection-criterion threshold (scale / standard error)
P.cb_pass2_prctile = 50;    % second pass: threshold = this percentile of the first-pass peak criteria;
                            % template = median z-scored waveform of the first-pass events

% ---------------- detection method 2: peaks of the smoothed z-scored trace ----------------
P.fp_threshold_sd = 2.5;    % minimum peak height (z units)
P.fp_smooth_ms    = 3;      % Savitzky-Golay (order 2) smoothing window

% ---------------- detection method 3: continuous wavelet transform ----------------
P.cwt_threshold   = 0.2;    % peak height as a fraction of the maximum |CWT| at the decay-matched scale

% ---------------- candidate scoring and merging ----------------
P.corr_threshold  = 0.5;    % methods 2 and 3: minimum correlation of the candidate window with the template
P.merge_ms        = 20;     % candidates from any method within this window are one event

% ---------------- exponential-decay filter ----------------
P.tau_ok_ms       = [5 100];% per-event single-exponential decay tau must lie in this open interval ...
P.r2_min          = 0.4;    % ... with fit R^2 at least this,
P.onset_min_sd    = 2.0;    % ... unless the one-sample onset jump is at least this many noise SDs

% ---------------- local baseline under each event (stacking correction) ----------------
P.tau_hi_prctile  = 80;     % events above this amplitude percentile build the bouton's median waveform
P.tau_min_events  = 5;      % fewer than this -> use all events
P.tau_prior       = [0.5 1.5]; % accept the bouton's decay tau only within this band x decay_ms
P.base_pre_ms     = 10;     % samples before onset included in the baseline fit
P.base_search_ms  = 10;     % +/- onset search radius for high-SNR events
P.base_fit_tau    = 2.0;    % fit window = baseline + this x bouton tau
P.base_penalty    = 0.05;   % multiplicative SSE penalty per sample^2 of onset displacement
P.base_snr_pin    = 2.0;    % SNR below which the onset is pinned to the detected sample
P.base_snr_full   = 5.0;    % SNR at which the full search radius is allowed

% ---------------- quantal classification (per bouton) ----------------
P.maxN            = 5;      % largest number of Gaussian components tried
P.quiet_ms        = 200;    % noise SD from samples at least this far from any event
P.min_events      = 30;     % fewer positive-amplitude events -> 'Insufficient'
P.q_bounds        = [0.3 2.5]; % bounds on the quantal size, in units of the first-peak reference
P.lrt_alpha       = 0.05;   % multiquantal needs LRT p below this ...
P.dbic_min        = 2;      % ... and BIC(1 component) - BIC(best) above this

% ---------------- data ----------------
P.fs_default      = 283;    % Hz, used only if a session has no Fs
end
