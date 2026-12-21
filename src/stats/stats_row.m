function r = stats_row(id, fig, panel, n_animal, n_bouton, group_means, test, stat, p, n, p_adj, correction)
%STATS_ROW  One row of the statistics sheet.
%
%   r = stats_row(id, fig, panel, n_animal, n_bouton, group_means, test, stat, p, n)
%
%   id           short name, e.g. "F1H-amp: L23 vs L4"
%   fig, panel   "Fig1", "H"
%   n_animal     animals contributing
%   group_means  text, e.g. "L23: 0.455 +/- 0.006 (n=1188); L4: ..."
%   test         test name as reported
%   stat, p      test statistic and (unadjusted) p-value

if nargin < 11 || isempty(p_adj), p_adj = p; end
if nargin < 12 || isempty(correction), correction = "none"; end
r = struct('id', string(id), 'figure', string(fig), 'panel', string(panel), ...
    'n_animal', double(n_animal), 'n_bouton', double(n_bouton), ...
    'group_means', string(group_means), 'test', string(test), ...
    'stat', double(stat), 'p', double(p), 'p_adj', double(p_adj), ...
    'correction', string(correction), 'n', string(n));
end
