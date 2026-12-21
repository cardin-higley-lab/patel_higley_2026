function R = load_figure_results(src)
%LOAD_FIGURE_RESULTS  Collect FIGDATA from figure1.mat ... figure4.mat (and supplement.mat).
%
%   R = load_figure_results(folder)     % searches folder and its subfolders
%   R = load_figure_results({file1, file2, ...})
%   R = load_figure_results()           % FIGDATA_Fig1 ... / STATS_Fig1 ... in the base workspace
%   R = load_figure_results(S)          % a struct with those variables as fields, e.g.
%                                       % S = struct('FIGDATA_Fig2', FIGDATA_Fig2, 'STATS_Fig2', STATS_Fig2)
%
%   R.FigN.FIGDATA, R.FigN.STATS, R.FigN.file for every figure found (N = 1..4), and
%   R.Supp for supplement.mat. Only FIGDATA_* is read: R.FigN.STATS is the statistics rows
%   stored in its panels (panel_stats). A file whose panels hold no statistics falls back to its STATS_* variable, if there is one.

if nargin < 1 || isempty(src)                 % variables already in the base workspace
    v = evalin('base', 'who');
    v = v(~cellfun(@isempty, regexp(v, '^(FIGDATA|STATS)_(Fig\d|Supp)$', 'once')));
    src = struct();
    for k = 1:numel(v), src.(v{k}) = evalin('base', v{k}); end
end
if isstruct(src)
    R = local_fromStruct(src);
    return;
end
if ischar(src) || isstring(src)
    L = [dir(fullfile(char(src), '**', 'figure*.mat')); dir(fullfile(char(src), '**', 'supplement.mat'))];
    files = fullfile({L.folder}, {L.name});
else
    files = cellstr(src);
end
R = struct();
for k = 1:numel(files)
    [~, nm] = fileparts(files{k});
    t = regexp(nm, '^figure(\d)$', 'tokens', 'once');
    if ~isempty(t), key = ['Fig' t{1}]; elseif strcmp(nm, 'supplement'), key = 'Supp'; else, continue; end
    if isfield(R, key)
        error('load_figure_results:duplicate', 'Two %s.mat files: %s and %s.', nm, R.(key).file, files{k});
    end
    fv = ['FIGDATA_' key];
    if ~ismember(fv, who('-file', files{k}))
        error('load_figure_results:noFigdata', '%s holds no %s.', files{k}, fv);
    end
    S = load(files{k}, fv);
    ST = panel_stats(S.(fv));                        % statistics travel inside the panels
    if isempty(ST) && ismember(['STATS_' key], who('-file', files{k}))
        T = load(files{k}, ['STATS_' key]); ST = T.(['STATS_' key]);   % older file: panels without stats
        fprintf('%s: no statistics in the FIGDATA panels (older file); using STATS_%s.\n', files{k}, key);
    end
    R.(key) = struct('FIGDATA', S.(fv), 'STATS', local_stats(ST), 'file', files{k});
end
if isempty(fieldnames(R)), error('load_figure_results:none', 'No figure1..4.mat or supplement.mat found.'); end
end

function T = local_stats(S)
% rebuild every row with stats_row, so files written before p_adj / correction existed
% (Figure 1) concatenate with the rest
T = [];
for i = 1:numel(S)
    s = S(i); pa = s.p; co = "none";
    if isfield(s, 'p_adj'), pa = s.p_adj; end
    if isfield(s, 'correction'), co = s.correction; end
    T = [T, stats_row(s.id, s.figure, s.panel, s.n_animal, s.n_bouton, s.group_means, ...
        s.test, s.stat, s.p, s.n, pa, co)]; %#ok<AGROW>
end
end

function R = local_fromStruct(V)
% the same rule as for files: statistics from the FIGDATA panels, else STATS_<key>
R = struct();
for key = {'Fig1', 'Fig2', 'Fig3', 'Fig4', 'Supp'}
    fv = ['FIGDATA_' key{1}]; sv = ['STATS_' key{1}];
    if ~isfield(V, fv), continue; end
    ST = panel_stats(V.(fv));
    if isempty(ST) && isfield(V, sv), ST = V.(sv); end
    R.(key{1}) = struct('FIGDATA', V.(fv), 'STATS', local_stats(ST), 'file', 'workspace');
end
if isempty(fieldnames(R))
    error('load_figure_results:none', 'No FIGDATA_Fig1..4 / FIGDATA_Supp variables found.');
end
end
