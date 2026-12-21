function write_xlsx(file, sheets)
%WRITE_XLSX  Write a formatted .xlsx workbook (no Excel, no toolbox; any OS).
%
%   write_xlsx(file, sheets)
%
%   sheets(k).name    sheet name (<= 31 characters, none of []:*?/\)
%   sheets(k).cells   cell array; each element a numeric/logical scalar, a char row or
%                     string scalar, or [] (blank). NaN / Inf are written blank.
%   sheets(k).style   (optional) array of style names or [] (same size as cells), one of
%                       "" / "plain"   Calibri 11
%                       "bold"         Calibri 11 bold
%                       "aptos"        Aptos Narrow 11
%                       "good"         Aptos Narrow 11, dark green on green  (FFC6EFCE)
%                       "neutral"      Aptos Narrow 11, dark yellow on yellow (FFFFEB9C)
%   sheets(k).widths  (optional) column widths, NaN = default
%

styleNames = ["plain", "bold", "aptos", "good", "neutral"];   % = cellXfs index 0..4
tmp = tempname; mkdir(tmp);
cleanup = onCleanup(@() rmdir(tmp, 's'));
mkdir(fullfile(tmp, '_rels')); mkdir(fullfile(tmp, 'xl')); mkdir(fullfile(tmp, 'xl', '_rels'));
mkdir(fullfile(tmp, 'xl', 'worksheets'));
nS = numel(sheets);

% ---- package parts ----
ct = ['<?xml version="1.0" encoding="UTF-8" standalone="yes"?>' newline ...
    '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">' ...
    '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>' ...
    '<Default Extension="xml" ContentType="application/xml"/>' ...
    '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>' ...
    '<Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>'];
for k = 1:nS
    ct = [ct sprintf(['<Override PartName="/xl/worksheets/sheet%d.xml" ContentType="application/' ...
        'vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'], k)]; %#ok<AGROW>
end
ct = [ct '</Types>'];
local_put(fullfile(tmp, '[Content_Types].xml'), ct);

local_put(fullfile(tmp, '_rels', '.rels'), ['<?xml version="1.0" encoding="UTF-8" standalone="yes"?>' newline ...
    '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">' ...
    '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>' ...
    '</Relationships>']);

wb = ['<?xml version="1.0" encoding="UTF-8" standalone="yes"?>' newline ...
    '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" ' ...
    'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><sheets>'];
rel = ['<?xml version="1.0" encoding="UTF-8" standalone="yes"?>' newline ...
    '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'];
for k = 1:nS
    nm = char(sheets(k).name);
    if numel(nm) > 31 || any(ismember(nm, '[]:*?/\')) || isempty(nm)
        error('write_xlsx:sheetName', 'Invalid sheet name "%s".', nm);
    end
    wb  = [wb  sprintf('<sheet name="%s" sheetId="%d" r:id="rId%d"/>', local_esc(nm), k, k)]; %#ok<AGROW>
    rel = [rel sprintf(['<Relationship Id="rId%d" Type="http://schemas.openxmlformats.org/' ...
        'officeDocument/2006/relationships/worksheet" Target="worksheets/sheet%d.xml"/>'], k, k)]; %#ok<AGROW>
end
local_put(fullfile(tmp, 'xl', 'workbook.xml'), [wb '</sheets></workbook>']);
rel = [rel sprintf(['<Relationship Id="rId%d" Type="http://schemas.openxmlformats.org/' ...
    'officeDocument/2006/relationships/styles" Target="styles.xml"/>'], nS + 1) '</Relationships>'];
local_put(fullfile(tmp, 'xl', '_rels', 'workbook.xml.rels'), rel);

local_put(fullfile(tmp, 'xl', 'styles.xml'), ['<?xml version="1.0" encoding="UTF-8" standalone="yes"?>' newline ...
    '<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">' ...
    '<fonts count="5">' ...
    '<font><sz val="11"/><name val="Calibri"/><family val="2"/></font>' ...
    '<font><b/><sz val="11"/><name val="Calibri"/><family val="2"/></font>' ...
    '<font><sz val="11"/><name val="Aptos Narrow"/><family val="2"/></font>' ...
    '<font><sz val="11"/><color rgb="FF006100"/><name val="Aptos Narrow"/><family val="2"/></font>' ...
    '<font><sz val="11"/><color rgb="FF9C5700"/><name val="Aptos Narrow"/><family val="2"/></font>' ...
    '</fonts>' ...
    '<fills count="4">' ...
    '<fill><patternFill patternType="none"/></fill>' ...
    '<fill><patternFill patternType="gray125"/></fill>' ...
    '<fill><patternFill patternType="solid"><fgColor rgb="FFC6EFCE"/><bgColor indexed="64"/></patternFill></fill>' ...
    '<fill><patternFill patternType="solid"><fgColor rgb="FFFFEB9C"/><bgColor indexed="64"/></patternFill></fill>' ...
    '</fills>' ...
    '<borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders>' ...
    '<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>' ...
    '<cellXfs count="5">' ...
    '<xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>' ...
    '<xf numFmtId="0" fontId="1" fillId="0" borderId="0" xfId="0" applyFont="1"/>' ...
    '<xf numFmtId="0" fontId="2" fillId="0" borderId="0" xfId="0" applyFont="1"/>' ...
    '<xf numFmtId="0" fontId="3" fillId="2" borderId="0" xfId="0" applyFont="1" applyFill="1"/>' ...
    '<xf numFmtId="0" fontId="4" fillId="3" borderId="0" xfId="0" applyFont="1" applyFill="1"/>' ...
    '</cellXfs>' ...
    '<cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles>' ...
    '</styleSheet>']);

% ---- sheets ----
for k = 1:nS
    C = sheets(k).cells;
    St = strings(size(C));
    if isfield(sheets, 'style') && ~isempty(sheets(k).style), St = string(sheets(k).style); end
    St(ismissing(St) | St == "") = "plain";
    [tf, sid] = ismember(St, styleNames);
    if ~all(tf(:)), error('write_xlsx:style', 'Unknown style "%s".', St(find(~tf, 1))); end
    sid = sid - 1;
    f = fullfile(tmp, 'xl', 'worksheets', sprintf('sheet%d.xml', k));
    fid = fopen(f, 'w', 'n', 'UTF-8');
    fprintf(fid, '%s\n', '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>');
    fprintf(fid, '%s', '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">');
    w = []; if isfield(sheets, 'widths'), w = sheets(k).widths; end
    if any(isfinite(w))
        fprintf(fid, '<cols>');
        for j = find(isfinite(w(:).'))
            fprintf(fid, '<col min="%d" max="%d" width="%.4f" customWidth="1"/>', j, j, w(j));
        end
        fprintf(fid, '</cols>');
    end
    fprintf(fid, '<sheetData>');
    letters = arrayfun(@local_col, 1:size(C,2), 'UniformOutput', false);
    for r = 1:size(C,1)
        parts = cell(1, size(C,2)); any_ = false;
        for j = 1:size(C,2)
            parts{j} = local_cell(C{r,j}, sprintf('%s%d', letters{j}, r), sid(r,j));
            any_ = any_ || ~isempty(parts{j});
        end
        if any_, fprintf(fid, '<row r="%d">%s</row>', r, [parts{:}]); end
    end
    fprintf(fid, '</sheetData></worksheet>');
    fclose(fid);
end

% ---- zip ----
zf = [tempname '.zip'];
zip(zf, {'[Content_Types].xml', '_rels', 'xl'}, tmp);
[ok, msg] = movefile(zf, file, 'f');
if ~ok, error('write_xlsx:move', 'Could not write %s: %s', file, msg); end
end


%% ======================================================================
function s = local_cell(v, ref, sid)
s = '';
st = ''; if sid > 0, st = sprintf(' s="%d"', sid); end
if isempty(v)
    if sid > 0, s = sprintf('<c r="%s"%s/>', ref, st); end
    return;
end
if (isnumeric(v) || islogical(v)) && isscalar(v)
    v = double(v);
    if ~isfinite(v)
        if sid > 0, s = sprintf('<c r="%s"%s/>', ref, st); end
        return;
    end
    s = sprintf('<c r="%s"%s><v>%s</v></c>', ref, st, local_num(v));
elseif ischar(v) || (isstring(v) && isscalar(v))
    if isstring(v) && ismissing(v)
        if sid > 0, s = sprintf('<c r="%s"%s/>', ref, st); end
        return;
    end
    s = sprintf('<c r="%s"%s t="inlineStr"><is><t xml:space="preserve">%s</t></is></c>', ref, st, local_esc(char(v)));
else
    error('write_xlsx:cell', 'Cell %s: unsupported value of class %s.', ref, class(v));
end
end

function t = local_num(v)
if v == round(v) && abs(v) < 1e15, t = sprintf('%d', v); else, t = sprintf('%.17g', v); end
end

function s = local_esc(s)
s = char(s);
s(s < 32 & s ~= 9 & s ~= 10 & s ~= 13) = [];          % control characters are not allowed
s = strrep(s, '&', '&amp;'); s = strrep(s, '<', '&lt;'); s = strrep(s, '>', '&gt;');
s = strrep(s, '"', '&quot;');
end

function c = local_col(j)
c = '';
while j > 0
    m = mod(j - 1, 26); c = [char(65 + m) c]; j = floor((j - 1) / 26); %#ok<AGROW>
end
end

function local_put(f, txt)
fid = fopen(f, 'w', 'n', 'UTF-8'); fprintf(fid, '%s', txt); fclose(fid);
end
