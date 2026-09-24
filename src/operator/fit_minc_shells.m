function fit_minc_shells()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% CALIBRATING THE NESTED-SHELL MINC AGAINST THE SAME RESOLVED TRUTH.
%
% Reviewer 1 asks for a comparison against standard MINC with physically derived
% shape factors, not only against the single-rate Kazemi closure. For that
% comparison to mean anything the two closures must be calibrated on the same
% data: the learned multirate spectrum is fitted to the resolved capillary
% imbibition of run_imb_truth, so the shell model is fitted to it as well.
%
% The shell model has ONE free parameter. A slab block of half-width a is divided
% into J shells of equal thickness, so the volume fractions are 1/J and the
% inter-shell conductance is g = D/d^2 with d = a/J, while the fracture sees the
% first shell across a half cell, 2g. Writing everything in the normalized time
% of the resolved run leaves a single dimensionless rate to fit, which is the
% matrix capillary diffusivity in disguise.
%
% Reported against the same curve: the single-rate closure with 2 parameters, the
% learned multirate operator with its nonnegative weights, and the shell model
% with one. That is the comparison on equal terms, and it prices the extra
% parameters through an information criterion as well.

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end

S = load('results/res_imb.mat'); res = S.res;
F = load('results/res_fit.mat'); O = F.O;
Swi = 0.1;

fprintf('=== SHELL MODEL FITTED TO THE RESOLVED IMBIBITION, ONE PARAMETER ===\n');
fprintf('%6s %4s %12s %12s %14s %12s\n','Lb [m]','J','rate a_s','R2 shells','R2 multirate','R2 single');
OUT = struct([]); q = 0;
for b = 1:numel(res)
  t = res(b).t; R = res(b).R; Rinf = R(end);
  s = [0; t/t(end)];
  rho = [0; (R-Swi)/(Rinf-Swi)];
  for J = [3 7 15]
    [aS, R2s, fit] = fitShells(s, rho, J);
    q = q + 1;
    OUT(q).Lb = res(b).Lb; OUT(q).J = J; OUT(q).aS = aS; OUT(q).R2 = R2s;
    OUT(q).s = s; OUT(q).rho = rho; OUT(q).fit = fit;
    fprintf('%6g %4d %12.4f %12.6f %14.6f %12.5f\n', ...
            res(b).Lb, J, aS, R2s, O.R2multi(b), O.R2single(b));
  end
end

fprintf('\n=== PARAMETER COUNT AND AICc ON THE RESOLVED CURVE (Lb = 5 m, J = 7) ===\n');
i7 = find([OUT.J]==7 & [OUT.Lb]==5, 1);
n = numel(OUT(i7).rho);
rssS = sum((OUT(i7).fit - OUT(i7).rho).^2);
st = O.store(2);
rssM = sum((st.rho_m - st.rho).^2);
rssK = sum((st.rho_s - st.rho).^2);
kM = nnz(st.c > 1e-6);
rows = { 'nested shells (physical)', rssS, 1
         'learned multirate',        rssM, kM
         'single-rate Kazemi',       rssK, 2 };
fprintf('%-28s %6s %14s %12s\n','closure','k','RSS','AICc');
for i = 1:size(rows,1)
  k = rows{i,3} + 1; rss = rows{i,2};
  aic = n*log(rss/n) + 2*k;
  if n-k-1 > 0, aic = aic + 2*k*(k+1)/(n-k-1); end
  fprintf('%-28s %6d %14.3e %12.2f\n', rows{i,1}, rows{i,3}, rss, aic);
end

% the rate to hand to the field solver, per block time scale
fprintf('\n=== THE RATE FOR THE FIELD SOLVER ===\n');
for J = [3 7 15]
  i = find([OUT.J]==J & [OUT.Lb]==5, 1);
  fprintf('J = %2d : a_s = %.4f per block time scale (my earlier construction assumed %d)\n', ...
          J, OUT(i).aS, J^2);
end
fprintf('the earlier construction was too fast by a factor of %.1f at J = 7, because it\n', ...
        49/OUT(find([OUT.J]==7 & [OUT.Lb]==5,1)).aS);
fprintf('assumed the block drains within the resolved run, which reaches only R = %.4f\n', res(2).R(end));

save('-v7','results/res_minc_shells_fit.mat','OUT');
fprintf('\nSaved: res_minc_shells_fit.mat\n');
end

function [aSbest, R2, fitBest] = fitShells(s, rho, J)
% one-parameter least squares on the dimensionless inter-shell rate
cand = logspace(-2, 3, 600);
best = inf; aSbest = cand(1); fitBest = [];
for i = 1:numel(cand)
  y = shellUptake(cand(i), J, s);
  e = sum((y - rho).^2);
  if e < best, best = e; aSbest = cand(i); fitBest = y; end
end
R2 = 1 - best/sum((rho-mean(rho)).^2);
end

function Sm = shellUptake(aS, J, s)
% nested shells driven by a unit step in the fracture saturation, from zero
b = ones(J,1)/J;
g = [2*aS; aS*ones(J-1,1)];
m = zeros(J,1); Sm = zeros(numel(s),1);
for n = 2:numel(s)
  ds = s(n)-s(n-1);
  % implicit tridiagonal step for stability at any ds
  A = zeros(J,J); r = zeros(J,1);
  for k = 1:J
    A(k,k) = b(k)/ds + g(k);
    r(k) = b(k)/ds*m(k);
    if k == 1
      r(k) = r(k) + g(1)*1;                 % the fracture is at saturation one
    else
      A(k,k-1) = -g(k);
    end
    if k < J
      A(k,k) = A(k,k) + g(k+1);
      A(k,k+1) = -g(k+1);
    end
  end
  m = A\r;
  Sm(n) = b.'*m;
end
end
