function run_stress_axes()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% DECOMPOSITION OF THE STRESS DEPENDENCE OF THE EFFECTIVE SHAPE FACTOR.
%
% Reviewer 3 asks how the reported variation of the effective shape factor is
% calculated and asks to separate the effect of the effective stress from the
% variation associated with the memory time scale. This script separates the
% two axes of
%
%     sigma_eff(tau, sigma') = sum_k b_k a_k(sigma') / (1 + tau a_k(sigma')),
%     a_k(sigma') = a_k^0 exp(-gamma_c sigma'),
%
% and reports, each labelled for what it is:
%   (1) the stress-only ratio at a FIXED memory time scale tau;
%   (2) its analytic bound, which is exp(gamma_c sigma'_max) and is reached
%       only in the limit tau -> 0;
%   (3) the memory-only ratio at fixed stress;
%   (4) the joint span over both axes, and its dependence on the tau grid;
%   (5) the sensitivity of both the stress-only ratio and the stress-blind
%       operator error to gamma_c, which is the parameter Reviewer 1 flags as
%       not derived from poroelasticity.
%
% Needs results/res_fit.mat only. No MRST.

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end

S = load('results/res_fit.mat'); O = S.O; st = O.store(2);
al0 = O.alpha; c = st.c; keep = c > 1e-6;
al0 = al0(keep); b = c(keep)/sum(c(keep));          % same spectrum the field runs use
fprintf('spectrum: %d active modes, alpha in [%.4g, %.4g] (normalized time)\n', ...
        numel(al0), min(al0), max(al0));

sigMax = 30;                                        % MPa, same range as run_stress_transfer
gcRef  = 0.03;                                      % 1/MPa, value used in run_stress_transfer

% ---------------- (1) stress-only ratio at fixed tau ----------------
tauGrid = logspace(-3, 2, 121).';
rStress = zeros(numel(tauGrid),1);
for i = 1:numel(tauGrid)
  rStress(i) = sigeff(b, al0, tauGrid(i), 0, gcRef) / ...
               sigeff(b, al0, tauGrid(i), sigMax, gcRef);
end
bound = exp(gcRef*sigMax);
fprintf('\n=== (1) STRESS-ONLY RATIO AT FIXED MEMORY TIME SCALE (gamma_c = %.3f 1/MPa) ===\n', gcRef);
fprintf('%10s %14s\n','tau','sigma_eff(0)/sigma_eff(30 MPa)');
for t = [0.01 0.1 1 10]
  fprintf('%10.2f %14.4f\n', t, sigeff(b,al0,t,0,gcRef)/sigeff(b,al0,t,sigMax,gcRef));
end
fprintf('range over tau in [1e-3, 1e2]: %.4f to %.4f\n', min(rStress), max(rStress));
fprintf('analytic bound exp(gamma_c sigma_max) = %.4f, attained as tau -> 0\n', bound);
fprintf('bound respected on the whole grid: %d\n', all(rStress <= bound + 1e-12));

% ---------------- (2) memory-only ratio at fixed stress ----------------
sigList = [0 10 20 30];
fprintf('\n=== (2) MEMORY-ONLY RATIO AT FIXED STRESS (tau from 1e-2 to 1e1) ===\n');
fprintf('%10s %14s\n','sigma [MPa]','ratio');
for s = sigList
  fprintf('%10.0f %14.4f\n', s, sigeff(b,al0,1e-2,s,gcRef)/sigeff(b,al0,1e1,s,gcRef));
end

% ---------------- (3) joint span and its dependence on the tau grid ----------------
fprintf('\n=== (3) JOINT SPAN OVER BOTH AXES, BY CHOICE OF TAU GRID ===\n');
fprintf('%12s %12s %14s\n','tau_min','tau_max','max/min');
spans = [];
for tmin = [0.005 0.01 0.0125 0.015 0.02 0.05]
  tmax = 10;
  vals = [];
  for t = [tmin tmax]
    for s = [0 sigMax]
      vals(end+1) = sigeff(b, al0, t, s, gcRef); %#ok<AGROW>
    end
  end
  sp = max(vals)/min(vals);
  spans(end+1,:) = [tmin tmax sp]; %#ok<AGROW>
  fprintf('%12.4f %12.1f %14.4f\n', tmin, tmax, sp);
end
fprintf('The joint span is a property of the chosen tau window, not of the stress range.\n');

% ---------------- (4) gamma_c sensitivity ----------------
gcList = [0.005 0.01 0.02 0.03 0.05 0.08 0.10 0.13 0.15].';
rS1 = zeros(size(gcList)); rS0 = zeros(size(gcList)); eBlind = zeros(size(gcList));
sUp = (0:0.02:6).';
for i = 1:numel(gcList)
  gc = gcList(i);
  rS1(i) = sigeff(b,al0,1,0,gc)/sigeff(b,al0,1,sigMax,gc);
  rS0(i) = exp(gc*sigMax);
  hi = uptakeStep(al0*exp(-gc*25), b, sUp);
  lo = uptakeStep(al0*exp(-gc*5),  b, sUp);
  eBlind(i) = sqrt(mean((lo-hi).^2))/sqrt(mean(hi.^2));
end
fprintf('\n=== (4) SENSITIVITY TO gamma_c ===\n');
fprintf('%10s %14s %14s %16s\n','gamma_c','ratio at tau=1','bound tau->0','stress-blind err');
for i = 1:numel(gcList)
  fprintf('%10.3f %14.4f %14.4f %15.1f%%\n', gcList(i), rS1(i), rS0(i), 100*eBlind(i));
end
gcNeeded = log(48.7)/sigMax;
fprintf('gamma_c that would make the STRESS-ONLY ratio reach 48.7 in the tau -> 0 limit: %.4f 1/MPa\n', gcNeeded);
fprintf('(the value used in run_stress_transfer is %.3f 1/MPa, a factor %.1f smaller)\n', gcRef, gcNeeded/gcRef);

% ---------------- store ----------------
A.tauGrid = tauGrid; A.rStress = rStress; A.bound = bound;
A.sigList = sigList; A.spans = spans;
A.gcList = gcList; A.ratio_tau1 = rS1; A.bound_tau0 = rS0; A.errBlind = eBlind;
A.gcRef = gcRef; A.sigMax = sigMax; A.alpha = al0; A.b = b;
save('-v7','results/res_stress_axes.mat','A');
fprintf('\nSaved: res_stress_axes.mat\n');
end

function v = sigeff(b, al0, tau, sig, gc)
a = al0(:)*exp(-gc*sig);
v = sum(b(:).*a./(1+tau*a));
end

function Sm = uptakeStep(al, b, s)
% backward-Euler multirate uptake driven by a unit step in S_f
J = numel(al); m = zeros(J,1); Sm = zeros(numel(s),1);
for n = 2:numel(s)
  ds = s(n)-s(n-1);
  m = (m + ds*al(:))./(1 + ds*al(:));
  Sm(n) = b(:).'*m;
end
end
