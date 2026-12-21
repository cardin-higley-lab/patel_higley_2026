function setup_paths()
%SETUP_PATHS  Put this folder's code on the MATLAB path: the root, src/ and its subfolders, and
%   demos/ and verification/ where present.
%
%   setup_paths()
%
%   Called by every entry point (plot_paper_figures, the demos, run_*); safe to call again.
%

root = fileparts(mfilename('fullpath'));
addpath(root);
for d = {'src', 'demos'}
    p = fullfile(root, d{1});
    if exist(p, 'dir'), addpath(genpath(p)); end
end
p = fullfile(root, 'verification');
if exist(p, 'dir'), addpath(p); end
end
