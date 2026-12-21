function files = export_figure_tables(src, outDir)
%EXPORT_FIGURE_TABLES  Statistics workbook and plotted-values workbook from figure1..4.mat.
%   Reads only FIGDATA: the statistics rows are the ones stored in its panels.
%
%   files = export_figure_tables(src, outDir)
%   files = export_figure_tables([], outDir)   % from FIGDATA_Fig1 ... in the workspace
%     src     folder holding figure1.mat ... figure4.mat (subfolders searched), a cell
%             array of those files, a struct of FIGDATA_FigN / STATS_FigN, or []: the
%             variables of the base workspace
%     outDir  where to write (default: src if a folder, else pwd)
%
%   statistics.xlsx      one row per test, in the format of the manuscript stats table:
%                        id, n_animal, group_means, np_test, np_p
%                        Green row: p < 0.05; yellow: not.
%   plotted_values.xlsx  one sheet per figure; one block per panel: the panel label in
%                        column A of its header row, then one column per plotted series.

setup_paths();
if nargin < 1, src = []; end
R = load_figure_results(src);
if nargin < 2 || isempty(outDir)
    if ischar(src) || isstring(src), outDir = char(src); else, outDir = pwd; end
end
if ~exist(outDir, 'dir'), mkdir(outDir); end
files = struct('statistics', fullfile(outDir, 'statistics.xlsx'), ...
               'values',     fullfile(outDir, 'plotted_values.xlsx'));
for f = struct2cell(files).'
    if exist(f{1}, 'file'), error('export_figure_tables:exists', '%s already exists.', f{1}); end
end
figs = sort(fieldnames(R));        % Fig1..Fig4, then Supp

% ---------------- statistics ----------------
hdr = {'id', 'n_animal', 'n_bouton', 'group_means', 'np_test', 'np_stat', 'np_p', 'np_n', 'np_p_adj', 'correction'};
ST = [];
for k = 1:numel(figs), ST = [ST, R.(figs{k}).STATS]; end %#ok<AGROW>
C = cell(numel(ST) + 1, numel(hdr)); S = strings(size(C));
C(1,:) = hdr; S(1,:) = "aptos";
for i = 1:numel(ST)
    s = ST(i);
    C(i+1,:) = {char(s.id), s.n_animal, s.n_bouton, char(s.group_means), char(s.test), s.stat, s.p, ...
                char(s.n), s.p_adj, char(s.correction)};
    if isfinite(s.p_adj) && s.p_adj < 0.05, S(i+1,:) = "good"; else, S(i+1,:) = "neutral"; end
end
w = nan(1, numel(hdr)); w([1 4 5 8 10]) = [30.14 84.57 34 26 40]; w([6 7 9]) = 11;
write_xlsx(files.statistics, struct('name', 'Statistics', 'cells', {C}, 'style', S, 'widths', w));

% ---------------- plotted values ----------------
sheets = struct('name', {}, 'cells', {}, 'style', {}, 'widths', {});
for k = 1:numel(figs)
    if strcmp(figs{k}, 'Supp'), n = 'S'; nm = 'Supplementary';
    else, n = str2double(figs{k}(4:end)); nm = sprintf('Figure %d', n); end
    [C, S, w] = local_layout(figure_value_blocks(n, R.(figs{k}).FIGDATA));
    sheets(end+1) = struct('name', nm, 'cells', {C}, 'style', S, 'widths', w); %#ok<AGROW>
end
write_xlsx(files.values, sheets);
fprintf('Wrote %s\nWrote %s\n', files.statistics, files.values);
end


%% ======================================================================
function [C, S, w] = local_layout(blocks)
% stack the panel blocks vertically, two blank rows apart
gap = 2; nCol = 1; nRow = 0;
for b = 1:numel(blocks)
    cols = local_trim(blocks(b).cols);
    blocks(b).cols = cols;
    nCol = max(nCol, 1 + numel(cols));
    len = 0; for j = 1:numel(cols), if ~isempty(cols{j}), len = max(len, numel(cols{j}{2})); end, end
    nRow = nRow + 1 + len + gap;
end
C = cell(nRow, nCol); S = strings(nRow, nCol); w = nan(1, nCol); w(1) = 16.8;
r = 1;
for b = 1:numel(blocks)
    C{r,1} = char(blocks(b).title); S(r,1) = "bold";
    len = 0;
    for j = 1:numel(blocks(b).cols)
        col = blocks(b).cols{j};
        if isempty(col), continue; end
        h = col{1}; v = col{2}; v = v(:);
        C{r, j+1} = h;
        w(j+1) = max([w(j+1), 12, numel(h) + 3], [], 'omitnan');
        for i = 1:numel(v)
            if isstring(v) || iscellstr(v), C{r+i, j+1} = char(string(v(i))); else, C{r+i, j+1} = double(v(i)); end
        end
        len = max(len, numel(v));
    end
    r = r + 1 + len + gap;
end
C = C(1:max(r - gap - 1, 1), :); S = S(1:size(C,1), :);
end

function cols = local_trim(cols)
% drop leading / trailing / repeated spacer columns
keep = true(1, numel(cols));
for j = 1:numel(cols)
    if isempty(cols{j}) && (j == 1 || isempty(cols{j-1})), keep(j) = false; end
end
cols = cols(keep);
while ~isempty(cols) && isempty(cols{end}), cols(end) = []; end
end
