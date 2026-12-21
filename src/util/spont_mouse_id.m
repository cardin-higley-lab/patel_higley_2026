function mu = spont_mouse_id(raw)
%SPONT_MOUSE_ID  Animal id ("m<number>") from a spontaneous session's mouse_ID text.
%
%   mu = spont_mouse_id(sessions{s}.mouse_ID)
%
%   Takes the first token "mouse", "animal" or "m" followed by digits (any case,
%   optional separator, leading zeros ignored), e.g. 'M03_bout' -> "m3".
%   Returns "" when no such token exists. Used only to count animals.
%

mu = "";
if isempty(raw), return; end
s = string(raw); s = s(~ismissing(s));
if isempty(s), return; end
s = char(s(1));
tok = regexp(s, '(?i)(?<![a-z0-9])(?:mouse|animal|m)[_\-\s]*0*(\d+)', 'tokens', 'once');
if isempty(tok) || isempty(tok{1}), return; end
mu = "m" + string(str2double(tok{1}));
end
