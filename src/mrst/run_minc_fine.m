function run_minc_fine()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% The MINC deployment case of run_minc_field, rerun with a tenfold finer output
% grid (600 steps over the 120 days instead of 60) for the two closures.
%
% With 60 output steps one step is 2 days, or 0.0583 pore volumes injected, so a
% breakthrough time read off that grid is quantized to it. The finer output
% gives the breakthrough and the rise of the water cut at a resolution the
% figure and the text can quote. Everything else is the published case.
%
% Needs MRST (see mrst_root.m). Writes results/res_minc_fine.mat in the layout
% of res_minc.mat, so figuresMINC can draw either.

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
r = mrst_root(); run(fullfile(r,'startup.m'));
mrstModule add ad-core ad-props ad-blackoil incomp

P = struct('nout', 600);
P.mode = 'multirate';  MU = mincFieldEval(P);
P.mode = 'singlerate'; SR = mincFieldEval(P);

R = struct();
R.MU = struct('t', MU.t, 'qO', MU.qO, 'qW', MU.qW, 'wc', MU.wc, 'rec', MU.rec);
R.SR = struct('t', SR.t, 'qO', SR.qO, 'qW', SR.qW, 'wc', SR.wc, 'rec', SR.rec);
R.OOIP = MU.OOIP;
R.nout = 600;

fprintf('=== MINC DEPLOYMENT CASE, 600 OUTPUT STEPS ===\n');
fprintf('%-12s %10s %10s %10s\n', '', 'recovery', 'bt [d]', 'bt [PVI]');
fprintf('%-12s %10.4f %10.2f %10.4f\n', 'multirate', MU.recovery, MU.bt_days, MU.bt_PVI);
fprintf('%-12s %10.4f %10.2f %10.4f\n', 'single-rate', SR.recovery, SR.bt_days, SR.bt_PVI);
fprintf('operator gap %.2f points of the oil in place\n', 100*(SR.recovery - MU.recovery));

td = MU.t(:)/86400;
fprintf('\nwater cut reached, days after the start of injection:\n');
fprintf('%-8s %10s %12s\n', 'level', 'multirate', 'single-rate');
for lvl = [0.1 0.5 0.8 0.9]
  fprintf('%-8.1f %10.1f %12.1f\n', lvl, firstAbove(td, MU.wc, lvl), firstAbove(td, SR.wc, lvl));
end
dwc = MU.wc(:) - SR.wc(:);
sgn = sign(dwc); sgn(sgn == 0) = 1;
ix = find(diff(sgn) ~= 0);
fprintf('water-cut curves cross at: %s days\n', mat2str(round(td(ix+1)', 1)));
[mx, im] = max(dwc);
fprintf('largest excess of the multirate water cut: %.3f at %.1f days\n', mx, td(im));
recGap = SR.rec(:) - MU.rec(:);
iLast = find(recGap <= 0, 1, 'last');
if isempty(iLast), iLast = 0; end
if iLast < numel(td)
  fprintf('the multirate recovery is below the single-rate one at every output after %.1f days\n', ...
          td(max(iLast,1)));
end

save('-v7', 'results/res_minc_fine.mat', 'R');
fprintf('\nSaved: res_minc_fine.mat\n');
end

function tt = firstAbove(td, wc, lvl)
i = find(wc(:) >= lvl, 1);
if isempty(i), tt = NaN; else, tt = td(i); end
end
