function H = plot_paper_figures(src, varargin)
%PLOT_PAPER_FIGURES
%
%   H = plot_paper_figures(src)
%   H = plot_paper_figures()                 % from FIGDATA_Fig1 ... already in the workspace
%   H = plot_paper_figures('Figures', 2)     % the same, with options
%   H = plot_paper_figures(src, 'Figures', [2 3], 'SaveDir', 'output/plots', 'Format', 'pdf')
%
%   src        folder with figure1.mat ... figure4.mat (subfolders searched), a cell of files,
%              a struct with FIGDATA_FigN / STATS_FigN fields, or [] / omitted: the
%              FIGDATA_FigN (and STATS_FigN) variables of the base workspace
%   'Figures'  which figures to draw (default: every one found)
%   'SaveDir'  if given, each figure is exported there as Figure<n>.<Format>
%   'Format'   'pdf' (default, vector) | 'png' | 'svg' ...
%   'Supplement' true: also draw the supplementary panels if supplement.mat is found
%
%   Stars: p < 0.05 *, < 0.01 **, < 0.001 ***, else ns (adjusted p where there is one).
%   Example panels (traces, images) are not drawn. Horizontal jitter of point clouds is
%   for display only.

setup_paths();
if nargin < 1, src = []; end
if (ischar(src) || isstring(src)) && any(strcmpi(src, {'Figures', 'SaveDir', 'Format', 'Supplement'}))
    varargin = [{src}, varargin]; src = [];      % options only: use the workspace variables
end
ip = inputParser;
ip.addParameter('Figures', []);
ip.addParameter('SaveDir', '');
ip.addParameter('Format', 'pdf');
ip.addParameter('Supplement', true);
ip.parse(varargin{:});
o = ip.Results;
R = load_figure_results(src);
H = struct();
for k = 1:4
    key = sprintf('Fig%d', k);
    if ~isfield(R, key) || (~isempty(o.Figures) && ~ismember(k, o.Figures)), continue; end
    F = R.(key).FIGDATA; ST = R.(key).STATS;
    switch k
        case 1, H.(key) = local_fig1(F, ST);
        case 2, H.(key) = local_fig2(F, ST);
        case 3, H.(key) = local_fig3(F, ST);
        case 4, H.(key) = local_fig4(F, ST);
    end
    if ~isempty(o.SaveDir)
        if ~exist(o.SaveDir, 'dir'), mkdir(o.SaveDir); end
        f = fullfile(o.SaveDir, sprintf('Figure%d.%s', k, o.Format));
        if any(strcmpi(o.Format, {'pdf', 'svg', 'eps'}))
            exportgraphics(H.(key), f, 'ContentType', 'vector');
        else
            exportgraphics(H.(key), f, 'Resolution', 300);
        end
    end
end
if o.Supplement && isfield(R, 'Supp')
    H.Supp = local_supp(R.Supp.FIGDATA, R.Supp.STATS);
    if ~isempty(o.SaveDir)
        f = fullfile(o.SaveDir, ['Supplement.' o.Format]);
        if any(strcmpi(o.Format, {'pdf', 'svg', 'eps'})), exportgraphics(H.Supp, f, 'ContentType', 'vector');
        else, exportgraphics(H.Supp, f, 'Resolution', 300); end
    end
end
end

%% ================================================================ Supplement
function fig = local_supp(F, ST)
K = local_style();
[fig, tl] = local_fig('Supplementary panels', 2, 4);

ax = local_tile(tl, 'S1C'); Z = F.S1C_boutonFWHM;
histogram(ax, Z.L23.y, 14, 'FaceColor', K.L23, 'EdgeColor', 'none');
xline(ax, Z.psfFWHMum, 'r--', 'PSF', 'LabelVerticalAlignment', 'top');
xlabel(ax, 'Bouton FWHM (\mum)'); ylabel(ax, 'count'); xlim(ax, [0 max(Z.L23.y) * 1.05]);

ax = local_tile(tl, 'S1C'); D = F.S1C_nnSameDiff;
be = 0:1:max([D.sameAxon.y; D.diffAxon.y; 1]) + 1;
histogram(ax, D.sameAxon.y, be, 'Normalization', 'probability', 'FaceColor', K.L23, 'FaceAlpha', 0.7, ...
    'EdgeColor', 'none', 'DisplayName', 'same axon');
histogram(ax, D.diffAxon.y, be, 'Normalization', 'probability', 'FaceColor', [0.6 0.6 0.6], 'FaceAlpha', 0.6, ...
    'EdgeColor', 'none', 'DisplayName', 'diff. axon');
xlabel(ax, 'NN distance (\mum)'); ylabel(ax, 'Probability'); legend(ax, 'Box', 'off');

for k = {'L23', 'L4'}
    ax = local_tile(tl, 'S1D'); C = F.S1D_nnCDF.(k{1});
    plot(ax, C.x, C.y, '-', 'Color', [0.55 0.55 0.55], 'LineWidth', 2);
    xlabel(ax, 'Nearest neighbor distance (\mum)'); ylabel(ax, 'Probability');
    title(ax, sprintf('S1D  %s', K.name.(k{1})), 'FontWeight', 'normal', 'FontSize', 11);
    xlim(ax, [0 20]); ylim(ax, [0 1.02]);
end

ax = local_tile(tl, 'S3B'); D = F.S3B_deltaPPR;
g = {D.within.y, D.across.y, D.shuffle.y}; col = {[0.1 0.1 0.1], [0.35 0.35 0.35], [0.6 0.6 0.6]};
for j = 1:3, local_points(ax, j, g{j}, col{j}, true, 80 + j); local_meanbar(ax, j, g{j}); end
top = max([vertcat(g{:}); eps]);
local_bracket(ax, 1, 2, 1.04*top, local_p(ST, 'S3B-|dPPR|: within vs across'));
local_bracket(ax, 1, 3, 1.14*top, local_p(ST, 'S3B-|dPPR|: within vs shuffle'));
set(ax, 'XTick', 1:3, 'XTickLabel', {'within', 'across', 'shuffle'}); xlim(ax, [0.4 3.6]);
ylim(ax, [0 1.25*top]); ylabel(ax, '\DeltaPPR');

for m = {'S3E_synapsesPerNeuron', 'S3E', 'Synaptic contacts'; 'S3F_targetsPerNeuron', 'S3F', 'Unique targets'}.'
    ax = local_tile(tl, m{2}); P = F.(m{1});
    for k = 1:2, c = {'L23', 'L4'}; y = P.(c{k}).y;
        local_points(ax, k, y, K.(c{k}), true, 90 + k); local_meanbar(ax, k, y); end
    set(ax, 'XTick', 1:2, 'XTickLabel', {K.name.L23, K.name.L4}); xlim(ax, [0.4 2.6]); ylabel(ax, m{3});
    yl = ylim(ax); ylim(ax, [0 yl(2)]);
end
end

%% ================================================================ Figure 1
function fig = local_fig1(F, ST)
K = local_style();
[fig, tl] = local_fig('Figure 1', 2, 3);
L = {'L4', 'L23'};

ax = local_tile(tl, 'G');
for k = 1:2, G = F.G_ampVsTau.(L{k}); c = K.(L{k});
    scatter(ax, G.x, G.y, 12, c, 'filled', 'DisplayName', K.name.(L{k}));
    plot(ax, G.fitX, G.fitY, '-', 'Color', 0.6*c, 'LineWidth', 2, 'HandleVisibility', 'off');
end
xlabel(ax, 'Amplitude (\DeltaF/F)'); ylabel(ax, '\tau decay (ms)'); ylim(ax, [0 150]);
legend(ax, 'Box', 'off', 'Location', 'northeast');

for m = {'amp', 'Amp (\DeltaF/F0)', 'F1H-amp: L23 vs L4'; 'isi', 'Interval (s)', 'F1H-isi: L23 vs L4'}.'
    ax = local_tile(tl, 'H');
    for k = 1:2, D = F.(['H_' m{1} 'CDF']).(L{k});
        stairs(ax, D.x, D.y, 'Color', K.(L{k}), 'LineWidth', 1.5, 'DisplayName', K.name.(L{k}));
    end
    xlabel(ax, m{2}); ylabel(ax, 'Cumulative probability'); ylim(ax, [0 1.05]);
    local_star(ax, mean(xlim(ax)), 1.0, local_p(ST, m{3}));
    if strcmp(m{1}, 'amp'), legend(ax, 'Box', 'off', 'Location', 'southeast'); end
end

ax = local_tile(tl, 'J'); J = F.J_quantalClass;
Y = [J.L23.y(:).'; J.L4.y(:).'];                       % rows: layer; columns: uni, multi
b = bar(ax, 1:2, Y, 0.8, 'stacked', 'EdgeColor', 'none');
b(1).FaceColor = 'flat'; b(2).FaceColor = 'flat';
b(1).CData = 0.55 * [K.L23; K.L4]; b(2).CData = [K.L23; K.L4];
for k = 1:2
    text(ax, k, Y(k,1)/2, 'Uni', 'Rotation', 90, 'HorizontalAlignment', 'center', 'Color', 'w');
    text(ax, k, Y(k,1) + Y(k,2)/2, 'Multi', 'Rotation', 90, 'HorizontalAlignment', 'center', 'Color', 'w');
end
set(ax, 'XTick', 1:2, 'XTickLabel', {K.name.L23, K.name.L4}); ylim(ax, [0 100]); xlim(ax, [0.4 2.6]);
ylabel(ax, '% of boutons');

ax = local_tile(tl, 'K');
yline(ax, 1, '--', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
for k = 1:2, D = F.K_ampVsISI.(L{k}); c = K.(L{k});
    errorbar(ax, D.x, D.y, D.sem, 'o', 'Color', c, 'MarkerSize', 4, 'LineWidth', 1, ...
        'DisplayName', sprintf('%s %s', K.name.(L{k}), local_stars(local_p(ST, ['F1K-amp vs ISI ' L{k}]))));
    plot(ax, D.fitX, D.fitY, '-', 'Color', c, 'LineWidth', 2, 'HandleVisibility', 'off');
end
xlabel(ax, 'Inter-event interval (ms)'); ylabel(ax, 'Normalized amp');
legend(ax, 'Box', 'off', 'Location', 'northwest');
end

%% ================================================================ Figure 2
function fig = local_fig2(F, ST)
K = local_style();
[fig, tl] = local_fig('Figure 2', 2, 4);
C3 = {'L4', 'L23', 'L23_jGCaMP8f'}; L = {'L23', 'L4'}; M = {'STP', 'CV2'};

ax = local_tile(tl, 'F'); pF = F.F_ampPotencyTrain.displayPulses;
yline(ax, 1, '--', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
for k = 1:3, A = F.F_ampPotencyTrain.(C3{k}); c = K.(C3{k}); x = pF(pF <= numel(A.yAmplitude));
    errorbar(ax, x, A.yAmplitude(x), A.semAmplitude(x), '-o', 'Color', c, 'MarkerSize', 4, ...
        'MarkerFaceColor', 'w', 'HandleVisibility', 'off');
    errorbar(ax, x, A.yPotency(x), A.semPotency(x), '-o', 'Color', c, 'MarkerSize', 4, ...
        'MarkerFaceColor', c, 'DisplayName', K.name.(C3{k}));
end
xlabel(ax, 'Stim number'); ylabel(ax, 'Norm. amp (open) / potency (filled)'); ylim(ax, [0 1.1]);
legend(ax, 'Box', 'off', 'Location', 'southeast');

ax = local_tile(tl, 'G'); pG = F.G_successTrain.displayPulses;
for k = 1:3, G = F.G_successTrain.(C3{k}); c = K.(C3{k}); x = pG(pG <= numel(G.y));
    errorbar(ax, x, G.y(x), G.sem(x), '-o', 'Color', c, 'MarkerSize', 4, 'MarkerFaceColor', c);
end
xlabel(ax, 'Stim number'); ylabel(ax, 'P(success)'); ylim(ax, [0 1.05]);

for p = {'I_N', 'N', 'F2I-N %s: L23 vs L4', 1; 'I_PvPulse1', 'P_v (pulse 1)', 'F2I-Pv(P1) %s: L23 vs L4', NaN}.'
    ax = local_tile(tl, 'I');
    if isfinite(p{4}), yline(ax, p{4}, '--', 'Color', [0.6 0.6 0.6]); end
    top = 0;
    for m = 1:2
        for k = 1:2, x0 = 3*(m-1) + k; y = F.(p{1}).(M{m}).(L{k}).y; c = K.(L{k});
            local_points(ax, x0, y, c, strcmp(p{1}, 'I_N'), 100*m + k);
            local_meanbar(ax, x0, y); top = max([top; y(:)]);
        end
        local_bracket(ax, 3*(m-1) + 1, 3*(m-1) + 2, 1.08*top, local_p(ST, sprintf(p{3}, M{m})));
    end
    set(ax, 'XTick', [1.5 4.5], 'XTickLabel', {'STP', 'CV^2'}); xlim(ax, [0.3 5.7]); ylabel(ax, p{2});
    ylim(ax, [0 1.25*max(top, eps)]);
end

pJ = F.J_PvTrain.displayPulses;
for m = 1:2
    ax = local_tile(tl, 'J');
    for k = 1:2, J = F.J_PvTrain.(M{m}).(L{k}); S = F.J_PvTrain.success.(L{k}); c = K.(L{k});
        x = pJ(pJ <= numel(J.y));
        errorbar(ax, x, J.y(x), J.sem(x), '-o', 'Color', c, 'MarkerSize', 4, 'MarkerFaceColor', c, ...
            'DisplayName', K.name.(L{k}));
        plot(ax, x, S.y(x), '--', 'Color', c, 'HandleVisibility', 'off');
    end
    xlabel(ax, 'Stim number'); ylabel(ax, sprintf('P_v (%s); dashed P(s)', strrep(M{m}, 'CV2', 'CV^2')));
    ylim(ax, [0 1.05]); if m == 1, legend(ax, 'Box', 'off', 'Location', 'southeast'); end
end

ax = local_tile(tl, 'K');
for k = 1:2, D = F.K_maxMeanVsN.(L{k}); c = K.(L{k});
    scatter(ax, D.x, D.y, 14, c, 'filled', 'DisplayName', sprintf('%s %s', K.name.(L{k}), ...
        local_stars(local_p(ST, sprintf('F2K-max/mean vs N %s: Spearman', L{k})))));
    plot(ax, D.fitX, D.fitY, '-', 'Color', c, 'LineWidth', 1.5, 'HandleVisibility', 'off');
end
xlabel(ax, 'N'); ylabel(ax, 'Max/mean amp'); legend(ax, 'Box', 'off', 'Location', 'northeast');
end

%% ================================================================ Figure 3
function fig = local_fig3(F, ST)
K = local_style();
[fig, tl] = local_fig('Figure 3', 2, 3);
L = {'L23', 'L4'};

for m = {'B_deltaN', '\DeltaN', 'dN'; 'B_deltaPv', '\DeltaP_v', 'dPv'}.'
    ax = local_tile(tl, 'B'); D = F.(m{1});
    g = {D.within.y, D.across.y, D.shuffle.y}; col = {[0.1 0.1 0.1], [0.35 0.35 0.35], [0.6 0.6 0.6]};
    for j = 1:3, local_points(ax, j, g{j}, col{j}, true, 30 + j); local_meanbar(ax, j, g{j}); end
    top = max([vertcat(g{:}); eps]);
    local_bracket(ax, 1, 2, 1.04*top, local_p(ST, sprintf('F3B-|%s|: within vs across', m{3})));
    local_bracket(ax, 1, 3, 1.14*top, local_p(ST, sprintf('F3B-|%s|: within vs shuffle', m{3})));
    set(ax, 'XTick', 1:3, 'XTickLabel', {'within', 'across', 'shuffle'}); xlim(ax, [0.4 3.6]);
    ylim(ax, [0 1.25*top]); ylabel(ax, m{2});
end

for m = {'C_phi', 'Release correlation (\phi)', 'F3C-phi'; 'D_noiseCorr', 'Amplitude correlation (r)', 'F3D-r'}.'
    ax = local_tile(tl, m{1}(1)); P = F.(m{1});
    yline(ax, 0, '--', 'Color', [0.6 0.6 0.6]);
    for k = 1:2, c = K.(L{k}); W = P.(L{k}).within; A = P.(L{k}).across;
        xw = k - 0.22; xa = k + 0.22;
        if isfield(W, 'x'), scatter(ax, W.x - W.xCenter + xw, W.y, 14, c, 'filled');
                            scatter(ax, A.x - A.xCenter + xa, A.y, 14, [0.35 0.35 0.35], 'filled');
        else, local_points(ax, xw, W.y, c, true, 40 + k); local_points(ax, xa, A.y, [0.35 0.35 0.35], true, 50 + k);
        end
        local_meanbar(ax, xw, W.y); local_meanbar(ax, xa, A.y);
        top = max([W.y; A.y; 0]);
        local_star(ax, xw, max([W.y; 0]) + 0.06, local_p(ST, sprintf('%s %s: within vs 0', m{3}, L{k})));
        local_bracket(ax, xw, xa, top + 0.16, local_p(ST, sprintf('%s %s: within vs across', m{3}, L{k})));
    end
    set(ax, 'XTick', 1:2, 'XTickLabel', {K.name.L23, K.name.L4}); xlim(ax, [0.4 2.6]);
    ylim(ax, [-1 1.25]); ylabel(ax, m{2});
end

for m = {'F_contactsPerTarget', 'F', 'Average contacts per target'; 'G_targetTypes', 'G', 'Unique target types'}.'
    ax = local_tile(tl, m{2}); P = F.(m{1});
    for k = 1:2, y = P.(L{k}).y; local_points(ax, k, y, K.(L{k}), false, 60 + k); local_meanbar(ax, k, y); end
    set(ax, 'XTick', 1:2, 'XTickLabel', {K.name.L23, K.name.L4}); xlim(ax, [0.4 2.6]); ylabel(ax, m{3});
    yl = ylim(ax); ylim(ax, [0 yl(2)]);
end
end

%% ================================================================ Figure 4
function fig = local_fig4(F, ST)
K = local_style();
[fig, tl] = local_fig('Figure 4', 1, 3);
L = {'L23', 'L4'};
for m = {'B_ampRatio', '\DeltaAmp (L/Q)', 1, 'F4B-amp L/Q %s: vs 1'; ...
         'C_successDelta', '\DeltaP(success) (L-Q)', 0, 'F4C-P(success) L-Q %s: vs 0'; ...
         'D_noiseCorrDelta', '\DeltaAmp correlation (L-Q)', 0, 'F4D-r L-Q %s: vs 0'}.'
    ax = local_tile(tl, m{1}(1)); P = F.(m{1});
    yline(ax, m{3}, '--', 'Color', [0.6 0.6 0.6]);
    allY = [];
    for k = 1:2, y = P.(L{k}).y; local_points(ax, k, y, K.(L{k}), true, 70 + k); local_meanbar(ax, k, y);
        allY = [allY; y(:)]; end %#ok<AGROW>
    hi = max([allY; m{3}]); lo = min([allY; m{3}]); pad = 0.12*max(hi - lo, eps);
    for k = 1:2, local_star(ax, k, hi + pad, local_p(ST, sprintf(m{4}, L{k}))); end
    set(ax, 'XTick', 1:2, 'XTickLabel', {K.name.L23, K.name.L4}); xlim(ax, [0.4 2.6]);
    ylim(ax, [min(lo - pad, 0) hi + 2*pad]); ylabel(ax, m{2});
end
end

%% ================================================================ helpers
function K = local_style()
K.L23 = [0.80 0.50 0.80]; K.L4 = [0.50 0.80 0.50]; K.L23_jGCaMP8f = [0.85 0.10 0.45];
K.name = struct('L23', 'L2/3', 'L4', 'L4', 'L23_jGCaMP8f', 'L2/3 jGCaMP8f');
end

function [fig, tl] = local_fig(name, nr, nc)
fig = figure('Color', 'w', 'Name', name, 'NumberTitle', 'off', 'Position', [60 60 290*nc 260*nr]);
tl = tiledlayout(fig, nr, nc, 'TileSpacing', 'compact', 'Padding', 'compact');
end

function ax = local_tile(tl, letter)
ax = nexttile(tl); hold(ax, 'on');
set(ax, 'TickDir', 'out', 'Box', 'off', 'FontName', 'Arial', 'FontSize', 10, 'LineWidth', 1);
title(ax, letter, 'FontWeight', 'bold', 'FontSize', 14, 'HorizontalAlignment', 'left', ...
    'Units', 'normalized', 'Position', [-0.12 1.02 0]);
end

function local_points(ax, x0, y, c, filled, seed)
y = y(:); y = y(isfinite(y)); if isempty(y), return; end
rs = RandStream('twister', 'Seed', seed);
x = x0 + (rand(rs, numel(y), 1) - 0.5) * 0.36;
if filled, scatter(ax, x, y, 14, c, 'filled', 'MarkerFaceAlpha', 0.85);
else,      scatter(ax, x, y, 16, c, 'LineWidth', 0.8); end
end

function local_meanbar(ax, x0, y)
y = y(isfinite(y)); if isempty(y), return; end
plot(ax, x0 + [-0.2 0.2], mean(y) * [1 1], 'k-', 'LineWidth', 2.5);
end

function local_star(ax, x, y, p)
s = local_stars(p); if isempty(s), return; end
text(ax, x, y, s, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 11);
end

function local_bracket(ax, x1, x2, y, p)
s = local_stars(p); if isempty(s), return; end
plot(ax, [x1 x2], [y y], 'k-', 'LineWidth', 1);
text(ax, (x1 + x2)/2, y, s, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 11);
end

function s = local_stars(p)
if isempty(p) || ~isfinite(p), s = ''; elseif p < 0.001, s = '***'; elseif p < 0.01, s = '**';
elseif p < 0.05, s = '*'; else, s = 'ns'; end
end

function p = local_p(ST, id)
k = find([ST.id] == string(id), 1);
if isempty(k), p = NaN; warning('plot_paper_figures:noStat', 'No statistics row "%s".', id); return; end
p = ST(k).p_adj;
end
