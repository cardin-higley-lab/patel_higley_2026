function ST = panel_stats(FIG)
%PANEL_STATS  All statistics rows stored in the panels of one figure's FIGDATA.
%
%   ST = panel_stats(FIGDATA_FigN)
%
%   Panels in field order; within a panel, its .stats rows in order. Returns [] when no
%   panel has statistics.

ST = [];
for f = fieldnames(FIG).'
    p = FIG.(f{1});
    if isstruct(p) && isscalar(p) && isfield(p, 'stats') && ~isempty(p.stats)
        ST = [ST, p.stats(:).']; %#ok<AGROW>
    end
end
end
