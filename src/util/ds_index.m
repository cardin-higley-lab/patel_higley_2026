function V = ds_index(ds, base)
%DS_INDEX  Lookup from (session, bouton) of a pipeline struct to a dataset row.
%
%   V = ds_index(ds, base)      ds: dataset struct array (.session, .roi, .caimanIdx)
%                               base: segment struct with .session(i).caimanIdx, or []
%   r = ds_find_row(V, session, bouton)
%
%   A bouton is in the kept subset if a dataset row has its (session, roi), or, failing
%   that, its caimanIdx from base.
%

V.ds      = ds;
V.session = local_vec(ds, 'session');
V.roi     = local_vec(ds, 'roi');
V.caiman  = local_vec(ds, 'caimanIdx');
V.base    = [];
if isstruct(base) && isfield(base, 'session'), V.base = base; end
end

function v = local_vec(ds, f)
v = nan(1, numel(ds));
for k = 1:numel(ds)
    if isfield(ds(k), f) && ~isempty(ds(k).(f)), v(k) = ds(k).(f); end
end
end
