function B = figure_value_blocks(fig, F)
%FIGURE_VALUE_BLOCKS  Plotted values of one figure as labelled column blocks.
%
%   B = figure_value_blocks(n, FIGDATA_Fign)        n = 1..4
%   B = figure_value_blocks('S', FIGDATA_Supp)      supplementary panels
%
%   B(k).title  panel label, e.g. "Figure 1G"
%   B(k).cols   cell of {header, column vector}; an empty element is a blank spacer column
%
%   One block per plotted panel; every value a panel draws is in its block (per-point values,
%   or mean / SEM / n where the panel draws means). Used by export_figure_tables.
%

B = struct('title', {}, 'cols', {});
if ischar(fig) || isstring(fig), fig = char(fig); end
switch fig
    case 1, B = local_fig1(F);
    case 2, B = local_fig2(F);
    case 3, B = local_fig3(F);
    case 4, B = local_fig4(F);
    case 'S', B = local_supp(F);
end
end

%% ---------------------------------------------------------------- Figure 1
function B = local_fig1(F)
B = struct('title', {}, 'cols', {});
L = {'L23', 'L4'};
c = {};
for k = 1:2, G = F.G_ampVsTau.(L{k});
    c = [c, {{[lab(L{k}) ' amplitude (dF/F0)'], G.x}, {[lab(L{k}) ' tau decay (ms)'], G.y}, {}}]; end %#ok<AGROW>
for k = 1:2, G = F.G_ampVsTau.(L{k});
    c = [c, {{[lab(L{k}) ' fit amplitude'], G.fitX}, {[lab(L{k}) ' fit tau (ms)'], G.fitY}, {}}]; end %#ok<AGROW>
B(end+1) = blk('Figure 1G', c);
T_ = {'amp', 'Amplitude (dF/F0)'; 'isi', 'Interval (s)'};
for r_ = 1:size(T_,1), m = T_(r_,:);
    H = F.(['H_' m{1} 'CDF']); c = {};
    for k = 1:2
        c = [c, {{[lab(L{k}) ' ' lower(m{2})], H.(L{k}).x}, {[lab(L{k}) ' cumulative probability'], H.(L{k}).y}, {}}]; %#ok<AGROW>
    end
    B(end+1) = blk(['Figure 1H ' lower(strtok(m{2}))], c); %#ok<AGROW>
end
J = F.J_quantalClass;
B(end+1) = blk('Figure 1J', {{'Layer', ["L2/3"; "L4"]}, {'% uni', [J.L23.y(1); J.L4.y(1)]}, ...
    {'% multi', [J.L23.y(2); J.L4.y(2)]}, {'n uni', [J.L23.nUni; J.L4.nUni]}, {'n multi', [J.L23.nMulti; J.L4.nMulti]}});
K = F.K_ampVsISI; c = {{'Interval bin centre (ms)', K.L23.x}};
for k = 1:2, Kk = K.(L{k});
    c = [c, {{[lab(L{k}) ' normalized amplitude mean'], Kk.y}, {[lab(L{k}) ' SEM'], Kk.sem}, {[lab(L{k}) ' n events'], Kk.n}}]; end %#ok<AGROW>
c{end+1} = {};
for k = 1:2, Kk = K.(L{k});
    c = [c, {{[lab(L{k}) ' fit interval (ms)'], Kk.fitX}, {[lab(L{k}) ' fit amplitude'], Kk.fitY}, {}}]; end %#ok<AGROW>
B(end+1) = blk('Figure 1K', c);
end

%% ---------------------------------------------------------------- Figure 2
function B = local_fig2(F)
B = struct('title', {}, 'cols', {});
L = {'L23', 'L4'}; C3 = {'L4', 'L23', 'L23_jGCaMP8f'}; M = {'STP', 'CV2'};
pF = F.F_ampPotencyTrain.displayPulses; c = {{'Stim number', pF(:)}};
for k = 1:3, A = F.F_ampPotencyTrain.(C3{k}); n = lab(C3{k});
    c = [c, {{}, {[n ' amplitude mean'], sel(A.yAmplitude, pF)}, {[n ' amplitude SEM'], sel(A.semAmplitude, pF)}, ...
        {[n ' potency mean'], sel(A.yPotency, pF)}, {[n ' potency SEM'], sel(A.semPotency, pF)}}]; %#ok<AGROW>
end
B(end+1) = blk('Figure 2F', c);
pG = F.G_successTrain.displayPulses; c = {{'Stim number', pG(:)}};
for k = 1:3, G = F.G_successTrain.(C3{k}); n = lab(C3{k});
    c = [c, {{}, {[n ' P(success) mean'], sel(G.y, pG)}, {[n ' SEM'], sel(G.sem, pG)}}]; end %#ok<AGROW>
B(end+1) = blk('Figure 2G', c);
T_ = {'I_N', 'Figure 2I N', ''; 'I_PvPulse1', 'Figure 2I Pv', ' Pv(pulse 1)'};
for r_ = 1:size(T_,1), p = T_(r_,:);
    c = {};
    for m = 1:2
        for k = 1:2, c = [c, {{[M{m} ' ' lab(L{k}) p{3}], F.(p{1}).(M{m}).(L{k}).y}}]; end %#ok<AGROW>
        c{end+1} = {}; %#ok<AGROW>
    end
    B(end+1) = blk(p{2}, c); %#ok<AGROW>
end
pJ = F.J_PvTrain.displayPulses; c = {{'Stim number', pJ(:)}};
for k = 1:2, n = lab(L{k}); c{end+1} = {}; %#ok<AGROW>
    for m = 1:2, J = F.J_PvTrain.(M{m}).(L{k});
        c = [c, {{[n ' ' M{m} ' Pv mean'], sel(J.y, pJ)}, {[n ' ' M{m} ' SEM'], sel(J.sem, pJ)}}]; end %#ok<AGROW>
    S = F.J_PvTrain.success.(L{k});
    c = [c, {{[n ' P(success) mean'], sel(S.y, pJ)}, {[n ' P(success) SEM'], sel(S.sem, pJ)}}]; %#ok<AGROW>
end
B(end+1) = blk('Figure 2J', c);
c = {};
for k = 1:2, K = F.K_maxMeanVsN.(L{k});
    c = [c, {{[lab(L{k}) ' N (STP)'], K.x}, {[lab(L{k}) ' max/mean amplitude'], K.y}, {}}]; end %#ok<AGROW>
for k = 1:2, K = F.K_maxMeanVsN.(L{k});
    c = [c, {{[lab(L{k}) ' fit N'], K.fitX}, {[lab(L{k}) ' fit max/mean'], K.fitY}, {}}]; end %#ok<AGROW>
B(end+1) = blk('Figure 2K', c);
end

%% ---------------------------------------------------------------- Figure 3
function B = local_fig3(F)
B = struct('title', {}, 'cols', {});
L = {'L23', 'L4'};
T_ = {'B_deltaN', 'Figure 3B dN', 'dN'; 'B_deltaPv', 'Figure 3B dPv', 'dPv'};
for r_ = 1:size(T_,1), m = T_(r_,:);
    D = F.(m{1});
    B(end+1) = blk(m{2}, {{['|' m{3} '| within axon'], D.within.y}, {['|' m{3} '| across axons'], D.across.y}, ...
        {['|' m{3} '| shuffle'], D.shuffle.y}}); %#ok<AGROW>
end
T_ = {'C_phi', 'Figure 3C', 'phi'; 'D_noiseCorr', 'Figure 3D', 'r'};
for r_ = 1:size(T_,1), m = T_(r_,:);
    c = {};
    for k = 1:2, P = F.(m{1}).(L{k});
        c = [c, {{[lab(L{k}) ' ' m{3} ' within axon'], P.within.y}, {[lab(L{k}) ' ' m{3} ' across axons'], P.across.y}, {}}]; %#ok<AGROW>
    end
    B(end+1) = blk(m{2}, c); %#ok<AGROW>
end
T_ = {'F_contactsPerTarget', 'Figure 3F', 'contacts per target'; 'G_targetTypes', 'Figure 3G', 'target cell types'};
for r_ = 1:size(T_,1), m = T_(r_,:);
    P = F.(m{1});
    B(end+1) = blk(m{2}, {{[lab('L23') ' ' m{3}], P.L23.y}, {[lab('L4') ' ' m{3}], P.L4.y}}); %#ok<AGROW>
end
end

%% ---------------------------------------------------------------- Figure 4
function B = local_fig4(F)
B = struct('title', {}, 'cols', {});
T_ = {'B_ampRatio', 'Figure 4B', 'amplitude L/Q'; 'C_successDelta', 'Figure 4C', 'P(success) L-Q'; ...
         'D_noiseCorrDelta', 'Figure 4D', 'r L-Q (within axon)'};
for r_ = 1:size(T_,1), m = T_(r_,:);
    P = F.(m{1});
    B(end+1) = blk(m{2}, {{[lab('L23') ' ' m{3}], P.L23.y}, {[lab('L4') ' ' m{3}], P.L4.y}}); %#ok<AGROW>
end
end

%% ---------------------------------------------------------------- Supplement
function B = local_supp(F)
B = struct('title', {}, 'cols', {});
B(end+1) = blk('Figure S1C size', {{'L2/3 bouton FWHM (um)', F.S1C_boutonFWHM.L23.y}, ...
    {'PSF FWHM used (um)', F.S1C_boutonFWHM.psfFWHMum}});
B(end+1) = blk('Figure S1C NN', {{'same axon NN distance (um)', F.S1C_nnSameDiff.sameAxon.y}, ...
    {'different axon NN distance (um)', F.S1C_nnSameDiff.diffAxon.y}});
c = {};
for k = {'L23', 'L4'}
    D = F.S1D_nnCDF.(k{1});
    c = [c, {{[lab(k{1}) ' NN distance (um)'], D.x}, {[lab(k{1}) ' cumulative probability'], D.y}, {}}]; %#ok<AGROW>
end
B(end+1) = blk('Figure S1D', c);
D = F.S3B_deltaPPR;
B(end+1) = blk('Figure S3B', {{'|dPPR| within axon', D.within.y}, {'|dPPR| across axons', D.across.y}, ...
    {'|dPPR| shuffle', D.shuffle.y}});
B(end+1) = blk('Figure S3E', {{'L2/3 synaptic contacts', F.S3E_synapsesPerNeuron.L23.y}, ...
    {'L4 synaptic contacts', F.S3E_synapsesPerNeuron.L4.y}});
B(end+1) = blk('Figure S3F', {{'L2/3 unique targets', F.S3F_targetsPerNeuron.L23.y}, ...
    {'L4 unique targets', F.S3F_targetsPerNeuron.L4.y}});
end

%% ---------------------------------------------------------------- helpers
function b = blk(title, cols)
b = struct('title', string(title), 'cols', {cols});
end

function s = lab(c)
switch c
    case 'L23',          s = 'L2/3';
    case 'L23_jGCaMP8f', s = 'L2/3 jGCaMP8f';
    case 'L23_Scop',     s = 'L2/3 +Scop';
    otherwise,           s = c;
end
end

function v = sel(y, idx)
y = y(:); idx = idx(idx >= 1 & idx <= numel(y)); v = y(idx);
end
