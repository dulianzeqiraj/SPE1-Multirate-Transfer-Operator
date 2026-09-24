function setup()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
%SETUP  Prepare the repository for a MATLAB/Octave session.
%
%   Run this once from the repository root before running any script:
%       >> setup
%
%   It adds src/ (and the repo root) to the path and creates the results/
%   and figures/ output folders if they do not exist. Scripts write their
%   .mat outputs to results/ and their .png figures to figures/, RELATIVE
%   to the current directory, so keep the repository root as your working
%   directory when you run them.
%
%   Before running any src/mrst script, also make MRST reachable: set the
%   MRST_ROOT environment variable or edit mrst_root.m (see that file).

    here = fileparts(mfilename('fullpath'));
    cd(here);
    addpath(here);
    addpath(genpath(fullfile(here,'src')));
    if ~exist(fullfile(here,'results'),'dir'), mkdir(fullfile(here,'results')); end
    if ~exist(fullfile(here,'figures'),'dir'), mkdir(fullfile(here,'figures')); end

    fprintf('Repository paths added.\n');
    fprintf('Outputs: results/ (.mat), figures/ (.png), relative to the current directory.\n');
    if isempty(getenv('MRST_ROOT'))
        fprintf(['Note: MRST_ROOT is not set. src/operator runs without MRST; ', ...
                 'set MRST_ROOT (see mrst_root.m) before running src/mrst scripts.\n']);
    end
end
