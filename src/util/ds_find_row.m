function r = ds_find_row(V, sess, b)
%DS_FIND_ROW  Dataset row of bouton b of session sess ([] if not in the kept subset). See ds_index.
%

r = find(V.session == sess & V.roi == b, 1);
if isempty(r) && ~isempty(V.base) && sess <= numel(V.base.session)
    cid = V.base.session(sess).caimanIdx;
    if b <= numel(cid) && isfinite(cid(b))
        r = find(V.session == sess & V.caiman == cid(b), 1);
    end
end
if isempty(r), r = []; end
end
