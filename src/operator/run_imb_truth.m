function run_imb_truth()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% THE CALIBRATION DATA: resolved countercurrent imbibition into a slab of the
% sector rock, run to capillary equilibrium.
%
% Sector rock and fluids: permeability 1 mD, porosity 0.12, water 1 cP, oil
% 5 cP, Corey exponents 2, end points Swc = Sor = 0.1, capillary pressure
% falling linearly from 50 psi at Swc to zero at 1 - Sor. The slab is run for
% three thicknesses, 1, 2 and 4 m. In dimensionless time t/t_c the three
% curves must coincide, because the problem has no other length; the script
% prints by how much they do not, which measures the discretization error.
%
% In the first revision this run was stopped at an arbitrary time and the
% uptake was normalized by its last value, so the fitted spectrum carried
% neither a physical time scale nor a physical amplitude. Here the uptake is
% normalized by capillary equilibrium and the time by the capillary time of
% the block (see imbBlock1D).
%
% Needs MRST. Writes results/res_imb.mat.

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
r = mrst_root(); run(fullfile(r,'startup.m'));
mrstModule add ad-blackoil ad-core ad-props

Lblocks = [1 2 4];
res = struct([]);
for b = 1:numel(Lblocks)
  o = imbBlock1D(struct('L', Lblocks(b), 'N', 240));
  res(b).L = Lblocks(b); res(b).t = o.t; res(b).tD = o.tD; res(b).R = o.R; %#ok<*AGROW>
  res(b).rho = o.rho; res(b).tc_days = o.tc_days; res(b).Seq = o.Seq; res(b).P = o.P;
  fprintf('L = %g m: t_c = %.3f days, %d steps to tD = %.0f, uptake %.4f of equilibrium\n', ...
          Lblocks(b), o.tc_days, numel(o.t), o.tD(end), o.rho(end));
end
d12 = max(abs(res(1).rho - res(2).rho)); d24 = max(abs(res(2).rho - res(3).rho));
fprintf('largest difference between the curves in dimensionless time: %.2e and %.2e\n', d12, d24);
fprintf('t_c = %.4f L^2 days for this rock\n', res(2).tc_days/res(2).L^2);
i = @(x) interp1(res(2).tD, res(2).rho, x);
fprintf('uptake at tD = 0.1, 1, 10, 100, 1000: %.4f %.4f %.4f %.4f %.4f\n', ...
        i(0.1), i(1), i(10), i(100), i(1000));
% a finer grid, to show the curve is converged in space
of = imbBlock1D(struct('L', 2, 'N', 480));
dd = abs(of.rho - res(2).rho); [dmax, im] = max(dd);
fprintf('240 against 480 cells: largest difference %.2e at tD = %.2e, %.2e after tD = 0.01\n', ...
        dmax, res(2).tD(im), max(dd(res(2).tD > 0.01)));
res(2).rhoFine = of.rho;
save('-v7','results/res_imb.mat','res');
fprintf('Saved: res_imb.mat\n');
end
