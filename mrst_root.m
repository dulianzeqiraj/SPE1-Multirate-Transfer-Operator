function root = mrst_root()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
%MRST_ROOT  Locate the MRST installation used by the src/mrst scripts.
%
%   Resolution order:
%     1. the MRST_ROOT environment variable, if set;
%     2. an MRST-2026a folder placed inside this package, next to setup.m;
%     3. an mrst-2026a/MRST-2026a folder placed inside this package.
%   Either way, the target is the folder that contains MRST's startup.m.
%
%   The pure-numerics scripts (src/operator) do not need MRST and never
%   call this function.

    here = fileparts(mfilename('fullpath'));
    cand = {getenv('MRST_ROOT'), ...
            fullfile(here,'MRST-2026a'), ...
            fullfile(here,'mrst-2026a','MRST-2026a')};
    for i = 1:numel(cand)
        if ~isempty(cand{i}) && exist(fullfile(cand{i},'startup.m'),'file') == 2
            root = cand{i};
            return;
        end
    end
    error(['mrst_root: MRST not found. Set the MRST_ROOT environment ', ...
           'variable, or place the MRST-2026a folder (the one that ', ...
           'contains startup.m) inside this package next to setup.m.']);
end
