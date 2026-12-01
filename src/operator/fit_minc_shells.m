function fit_minc_shells()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% THE NESTED-SHELL MODEL CALIBRATED ON THE SAME RESOLVED UPTAKE.
%
% A slab of half-width L/2 is divided into J shells of equal thickness, with
% volume fractions 1/J. Shell k exchanges with shell k+1 at the rate g and the
% fracture sees the first shell across a half cell, at 2g. In the capillary
% time of the block this leaves one dimensionless rate to fit, which is the
% matrix capillary diffusivity of a linear diffusion. The fit is by least
% squares on the same points as the multirate spectrum and the single rate.
%
% Needs results/res_imb.mat and results/res_fit.mat. Writes
% results/res_minc_shells_fit.mat.

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end

F = load('results/res_fit.mat'); O = F.O;
tD = O.tD; rho = O.rho; n = numel(rho);
sst = sum((rho - mean(rho)).^2);

fprintf('%4s %14s %12s %12s\n', 'J', 'rate [1/t_c]', 'R2', 'rms');
OUT = struct([]); q = 0;
for J = [3 7 15 31]
  [aS, fit] = fitShells(tD, rho, J);
  q = q + 1;
  OUT(q).J = J; OUT(q).aS = aS; OUT(q).fit = fit; %#ok<*AGROW>
  OUT(q).R2 = 1 - sum((fit - rho).^2)/sst; OUT(q).rms = sqrt(mean((fit - rho).^2));
  fprintf('%4d %14.4f %12.6f %12.3e\n', J, aS, OUT(q).R2, OUT(q).rms);
end
fprintf('multirate, %d weights: R2 %.6f, rms %.3e\n', numel(O.al), O.R2multi, O.rmsMulti);
fprintf('single rate          : R2 %.6f, rms %.3e\n', O.R2single, O.rmsSingle);

% the three closures at the dimensionless times a simulator would sample
tq = [0.01 0.1 1 10 100 1000];
i7 = find([OUT.J] == 7, 1);
fprintf('\n%8s %10s %10s %10s %10s\n', 'tD', 'resolved', 'multirate', 'single', 'shells J=7');
for k = 1:numel(tq)
  fprintf('%8g %10.4f %10.4f %10.4f %10.4f\n', tq(k), interp1(tD, rho, tq(k)), ...
          interp1(tD, O.rhoM, tq(k)), interp1(tD, O.rhoS, tq(k)), interp1(tD, OUT(i7).fit, tq(k)));
end
save('-v7','results/res_minc_shells_fit.mat','OUT','n');
fprintf('\nSaved: res_minc_shells_fit.mat\n');
end

function [aBest, fitBest] = fitShells(tD, rho, J)
% one-parameter least squares on the dimensionless inter-shell rate
cand = logspace(-2, 4, 721);
best = inf; aBest = cand(1); fitBest = [];
for i = 1:numel(cand)
  y = shellUptake(cand(i), J, tD);
  e = sum((y - rho).^2);
  if e < best, best = e; aBest = cand(i); fitBest = y; end
end
end

function Sm = shellUptake(aS, J, tD)
% nested shells driven by a unit step in the fracture saturation, integrated
% exactly through the eigen-decomposition of the chain
b = ones(J,1)/J;
g = [2*aS; aS*ones(J-1,1)];                      % g(1): fracture to shell 1
A = zeros(J,J); r = zeros(J,1);
for k = 1:J
  A(k,k) = -g(k)/b(k);
  if k == 1, r(k) = g(1)/b(1); else, A(k,k-1) = g(k)/b(k); end
  if k < J
    A(k,k) = A(k,k) - g(k+1)/b(k);
    A(k,k+1) = g(k+1)/b(k);
  end
end
% dm/dt = A m + r, m(0) = 0, steady state m = 1
[V, D] = eig(A); lam = diag(D);
c0 = V\(-ones(J,1));                             % m(t) = 1 + V exp(lam t) c0
Sm = zeros(numel(tD),1);
for n = 1:numel(tD)
  m = 1 + real(V*(exp(lam*tD(n)).*c0));
  Sm(n) = b.'*m;
end
end
