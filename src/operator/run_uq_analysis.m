function run_uq_analysis()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% THE RECOVERY DISTRIBUTION OF THE SLAB SECTOR, BY SAMPLING THROUGH THE
% TWO-GROUP RESPONSE SURFACES.
%
% Every prior is sampled in the physical inputs, mapped to the two groups
% (Lambda, omega) and evaluated by interpolating the grids of run_uq_surface.
% No sector run is made here. Five closures are carried: multirate, single
% rate and nested shells with the kernel in the target form, and multirate
% and single rate with the kernel in the supply form. Reported:
%
%   1  the error of the interpolation at the directly simulated samples
%   2  three uncertain inputs (spacing, closure stress, effective stress)
%   3  seven uncertain inputs: in addition the compaction modulus, the
%      fracture porosity, the aperture and stiffness separately, and the
%      time-scale factor of the kernel, with first-order variance shares
%   4  the six families of the spacing distribution, each truncated to
%      2 to 20 m and to 1 to 40 m
%   5  the model form as an uncertainty: variance between the forms and the
%      closures against the variance within them
%   6  what the time-scale factor adds, with the kernel calibrated on the
%      rock at hand and with a kernel taken from another rock
%
% The distribution of the time-scale factor is taken from the validation
% suite: for the target form, the factors of the rising-level cases that meet
% its conditions; for the supply form, those of the fracture bands with no
% capillary pressure in the fracture; for another rock, the spread over the
% rock and fluid cases is added.
%
% Needs results/uq_surface_grid.mat, uq_surface_grid_supply.mat,
% uq_surface_mc.mat, res_forcing_forms.mat, res_validation_rock.mat,
% res_fit.mat. No MRST. Writes results/uq_analysis.mat.

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
Gd = load('results/uq_surface_grid.mat'); Gs = load('results/uq_surface_grid_supply.mat');
Mc = load('results/uq_surface_mc.mat'); spec = loadSpectrum();
C.PHIM = 0.12; C.Q = 20; C.VB = 210*210*1; C.tc = spec.tcCoef; C.vm = 0.75;
names = {'multirate, target','single rate, target','nested shells, target','multirate, supply','single rate, supply'};
form = [1 1 1 2 2];                                 % 1 target, 2 supply
ax = {log10(Gd.lamAx), log(Gd.omAx)};
F = cell(1,5);
for ic = 1:3, F{ic} = griddedInterpolant(ax, Gd.Y(:,:,ic), 'makima', 'nearest'); end
for ic = 1:2, F{3+ic} = griddedInterpolant(ax, Gs.Ys(:,:,ic), 'makima', 'nearest'); end
ev = @(ic, Lam, Om) F{ic}(log10(Lam), log(Om));
A = struct(); A.names = names;

% ---------------- 1. interpolation error ----------------
fprintf('=== 1. interpolation error at the directly simulated samples ===\n');
fprintf('%-24s %6s %10s %10s %10s %10s\n', 'closure', 'n', 'rms', 'bias', 'max', 'sd of Y');
clampLO = @(v, a) min(max(v, min(a)), max(a));
for ic = 1:4
  if ic <= 3, n = Mc.nRun(ic); y = Mc.Ymc(1:n,ic); else, n = numel(Gs.Ysmc); y = Gs.Ysmc(:); end
  e = ev(ic, clampLO(Mc.Lam(1:n), Gd.lamAx), clampLO(Mc.Om(1:n), Gd.omAx)) - y;
  A.interp(ic) = struct('n',n,'rms',sqrt(mean(e.^2)),'bias',mean(e),'max',max(abs(e)),'sdY',std(y));
  fprintf('%-24s %6d %10.2e %+10.2e %10.2e %10.4f\n', names{ic}, n, A.interp(ic).rms, A.interp(ic).bias, A.interp(ic).max, std(y));
end
out = Mc.Lam < min(Gd.lamAx) | Mc.Lam > max(Gd.lamAx) | Mc.Om < min(Gd.omAx) | Mc.Om > max(Gd.omAx);
fprintf('direct samples outside the grid: %d of %d; sample range Lambda %.3g to %.3g, omega %.3f to %.3f; grid %.3g to %.3g, %.3f to %.3f\n', ...
        nnz(out), numel(out), min(Mc.Lam), max(Mc.Lam), min(Mc.Om), max(Mc.Om), min(Gd.lamAx), max(Gd.lamAx), min(Gd.omAx), max(Gd.omAx));

% ---------------- the time-scale factor, from the validation suite ----------------
V = load('results/res_forcing_forms.mat'); G = V.G;
kT = [G.level.kT]; kT = kT(kT < 10);                % the cases that meet the conditions of the convolution
kS = [G.bandZero.kS];
R = load('results/res_validation_rock.mat'); kR = arrayfun(@(s) s.m.kappa, R.A);
K.target = [mean(log(kT)) std(log(kT))]; K.supply = [mean(log(kS)) std(log(kS))]; K.rock = std(log(kR));
fprintf('\ntime-scale factor: target form, %d level cases, median %.2f, sd of log %.3f; supply form, %d bands, median %.2f, sd of log %.3f; rock and fluid cases, %.2f to %.2f, sd of log %.3f\n', ...
        numel(kT), exp(K.target(1)), K.target(2), numel(kS), exp(K.supply(1)), K.supply(2), min(kR), max(kR), K.rock);
A.kappa = K; A.kT = kT; A.kS = kS; A.kR = kR;

N = 200000; rng(20261202);
names7 = {'spacing','aperture','stiffness','effective stress','compaction modulus','time-scale factor','fracture porosity'};
hd = @() fprintf('%-24s %8s %8s %8s %8s %8s %9s\n', 'closure', 'mean', 'sd', 'P10', 'P50', 'P90', 'P90-P10');

% ---------------- 2. three inputs ----------------
fprintf('\n=== 2. three uncertain inputs: spacing, closure stress, effective stress ===\n');
X = drawInputs(N, 'lognormal', [log(6) 0.5], [2 20], 0, [0 0]);
[Lam, Om, clamp] = groupsOf(C, X, Gd);
fprintf('samples outside the grid: %.2f%%\n', 100*clamp); hd();
Y3 = zeros(N,5);
for ic = 1:5
  Y3(:,ic) = ev(ic, Lam, Om); A.three(ic) = stats(Y3(:,ic)); pr(names{ic}, A.three(ic));
end
A.gap3 = gaps(Y3, X.L);
S3 = firstOrder(Y3(:,1), [X.L, X.b0.*X.Kni, X.sig]); S3s = firstOrder(Y3(:,4), [X.L, X.b0.*X.Kni, X.sig]);
fprintf('first-order shares, multirate target: spacing %.4f, closure stress %.4f, effective stress %.4f, rest %.4f\n', S3, 1-sum(S3));
fprintf('first-order shares, multirate supply: spacing %.4f, closure stress %.4f, effective stress %.4f, rest %.4f\n', S3s, 1-sum(S3s));
A.S3 = S3; A.S3supply = S3s;

% ---------------- 3. seven inputs ----------------
fprintf('\n=== 3. seven uncertain inputs ===\n');
Y7 = zeros(N,5); clampMax = 0;
Xt = drawInputs(N, 'lognormal', [log(6) 0.5], [2 20], 1, K.target);
Xs = Xt; Xs.kap = exp(K.supply(1) + K.supply(2)*(log(Xt.kap) - K.target(1))/K.target(2));   % same draws, the factor of the other form
for ic = 1:5
  if form(ic) == 1, X = Xt; else, X = Xs; end
  [Lam, Om, clamp] = groupsOf(C, X, Gd); clampMax = max(clampMax, clamp);
  Y7(:,ic) = ev(ic, Lam, Om); A.seven(ic) = stats(Y7(:,ic));
end
fprintf('samples outside the grid: at most %.2f%%\n', 100*clampMax); hd();
for ic = 1:5, pr(names{ic}, A.seven(ic)); end
A.gap7 = gaps(Y7, Xt.L);
Xm = [Xt.L, Xt.b0, Xt.Kni, Xt.sig, Xt.gc, Xt.kap, Xt.phif];
S7 = firstOrder(Y7(:,1), Xm); S7s = firstOrder(Y7(:,4), Xm); S7r = firstOrder(Y7(:,2), Xm);
fprintf('%-20s %12s %12s %12s\n', 'first-order share', 'multi target', 'multi supply', 'single target');
for i = 1:7, fprintf('%-20s %12.4f %12.4f %12.4f\n', names7{i}, S7(i), S7s(i), S7r(i)); end
fprintf('%-20s %12.4f %12.4f %12.4f\n', 'interactions', 1-sum(S7), 1-sum(S7s), 1-sum(S7r));
A.S7 = S7; A.S7supply = S7s; A.S7single = S7r; A.names7 = names7;
A.cdf7 = quantile(Y7, linspace(0.001,0.999,999));

% ---------------- 4. spacing families and their truncation ----------------
fprintf('\n=== 4. families of the spacing distribution, other inputs as in 3 ===\n');
fams = { 'lognormal, median 6 m, sd of log 0.5',  'lognormal',   [log(6) 0.5]
         'negative exponential, mean 6 m',        'exponential', [6 0]
         'gamma, shape 2, scale 3 m',             'gamma',       [2 3]
         'power law, exponent 2',                 'powerlaw',    [2 0]
         'power law, exponent 3',                 'powerlaw',    [3 0]
         'uniform',                               'uniform',     [0 0] };
lims = {[2 20], [1 40]};
for fm = 1:2
  if fm == 1, ic = 1; Kf = K.target; else, ic = 4; Kf = K.supply; end
  fprintf('%s\n%-40s | %-26s | %-26s\n', names{ic}, 'family', 'truncated to 2-20 m', 'truncated to 1-40 m');
  fprintf('%-40s | %8s %8s %8s | %8s %8s %8s\n', '', 'mean', 'P10', 'P90', 'mean', 'P10', 'P90');
  for i = 1:size(fams,1)
    for j = 1:2
      Xf = drawInputs(N, fams{i,2}, fams{i,3}, lims{j}, 1, Kf);
      [Lamf, Omf, cl] = groupsOf(C, Xf, Gd);
      yf = ev(ic, Lamf, Omf); s = stats(yf);
      A.fam(i,j,fm) = struct('name',fams{i,1},'lim',lims{j},'mean',s.mean,'sd',s.sd,'P',s.P,'clamp',cl, ...
                             'meanL', mean(Xf.L), 'medL', median(Xf.L));
    end
    fprintf('%-40s | %8.4f %8.4f %8.4f | %8.4f %8.4f %8.4f\n', fams{i,1}, A.fam(i,1,fm).mean, A.fam(i,1,fm).P(1), A.fam(i,1,fm).P(3), ...
            A.fam(i,2,fm).mean, A.fam(i,2,fm).P(1), A.fam(i,2,fm).P(3));
  end
  m1 = [A.fam(:,1,fm).mean]; m2 = [A.fam(:,2,fm).mean];
  fprintf('spread of the mean over the six families: %.4f at 2-20 m, %.4f at 1-40 m; largest change of a mean with the truncation %.4f; largest share of samples outside the grid %.2f%%\n', ...
          max(m1)-min(m1), max(m2)-min(m2), max(abs(m1-m2)), 100*max([A.fam(:,:,fm).clamp]));
end
fprintf('mean and median spacing of the six families at 2-20 m: ');
for i = 1:size(fams,1), fprintf('%.1f/%.1f  ', A.fam(i,1,1).meanL, A.fam(i,1,1).medL); end
fprintf('\n');

% ---------------- 5. the model form as an uncertainty ----------------
fprintf('\n=== 5. model form as a discrete uncertainty, seven inputs ===\n');
mu = mean(Y7); vw = var(Y7);
pairs = {'multirate, the two forms', [1 4]; 'target form: multirate, single rate, shells', [1 2 3]; ...
         'supply form: multirate, single rate', [4 5]; 'all five', 1:5};
for i = 1:size(pairs,1)
  k = pairs{i,2}; bw = var(mu(k), 1); wi = mean(vw(k));
  A.form(i) = struct('name', pairs{i,1}, 'between', bw, 'within', wi, 'share', bw/(bw + wi));
  fprintf('%-46s between %.5f, within %.5f, share of the model form %.3f\n', pairs{i,1}, bw, wi, bw/(bw + wi));
end
fprintf('means: %s\n', mat2str(round(mu,4)));

% ---------------- 6. what the time-scale factor adds ----------------
fprintf('\n=== 6. the time-scale factor ===\n');
for fm = 1:2
  if fm == 1, ic = 1; Kf = K.target; X = Xt; else, ic = 4; Kf = K.supply; X = Xs; end
  z = (log(X.kap) - Kf(1))/Kf(2);
  X0 = X; X0.kap = ones(N,1);                      [L0, O0] = groupsOf(C, X0, Gd); y0 = ev(ic, L0, O0);
  X1 = X; X1.kap = exp(Kf(1))*ones(N,1);           [L1, O1] = groupsOf(C, X1, Gd); y1 = ev(ic, L1, O1);
  Xr = X; Xr.kap = exp(Kf(1) + sqrt(Kf(2)^2 + K.rock^2)*z); [Lr, Or] = groupsOf(C, Xr, Gd); yr = ev(ic, Lr, Or);
  A.kappaEffect(fm) = struct('name', names{ic}, 'meanOne', mean(y0), 'sdOne', std(y0), 'meanMed', mean(y1), 'sdMed', std(y1), ...
                             'meanSame', mean(Y7(:,ic)), 'sdSame', std(Y7(:,ic)), 'meanRock', mean(yr), 'sdRock', std(yr));
  fprintf('%-20s factor one: mean %.4f sd %.4f; at its median: %.4f, %.4f; with its spread on the same rock: %.4f, %.4f; kernel from another rock: %.4f, %.4f\n', ...
          names{ic}, mean(y0), std(y0), mean(y1), std(y1), mean(Y7(:,ic)), std(Y7(:,ic)), mean(yr), std(yr));
end
A.lamAx = Gd.lamAx; A.omAx = Gd.omAx;
save('-v7','results/uq_analysis.mat','A');
fprintf('\nSaved: uq_analysis.mat\n');
end

% ================================================================ helpers
function pr(name, s)
fprintf('%-24s %8.4f %8.4f %8.4f %8.4f %8.4f %9.4f\n', name, s.mean, s.sd, s.P(1), s.P(2), s.P(3), s.P(3)-s.P(1));
end

function g = gaps(Y, L)
% single rate minus multirate within each form, and supply minus target for the multirate closure
d = {100*(Y(:,2) - Y(:,1)), 100*(Y(:,5) - Y(:,4)), 100*(Y(:,4) - Y(:,1))};
nm = {'single minus multirate, target form', 'single minus multirate, supply form', 'multirate, supply minus target form'};
for i = 1:3
  g(i) = struct('name', nm{i}, 'mean', mean(d{i}), 'P', quantile(d{i}, [0.1 0.5 0.9]), 'neg', mean(d{i} < 0), 'cL', corr(d{i}, log(L))); %#ok<AGROW>
  fprintf('%-38s mean %+6.2f, P10 %+6.2f, P50 %+6.2f, P90 %+6.2f points, negative in %.1f%% of the samples\n', ...
          nm{i}, g(i).mean, g(i).P, 100*g(i).neg);
end
end

function [Lam, Om] = toGroups(C, L, b0, Kni, sig, gc, kap, phif0)
r = 1 - sig./(Kni.*b0 + sig/C.vm);
phif = phif0.*r;
Om = phif./(phif + C.PHIM);
tau = C.tc*L.^2.*exp(gc.*sig)./kap;                 % days
Lam = ((phif + C.PHIM)*C.VB/C.Q)./tau;
end

function [Lam, Om, clamp] = groupsOf(C, X, Gd)
[Lam, Om] = toGroups(C, X.L, X.b0, X.Kni, X.sig, X.gc, X.kap, X.phif);
out = Lam < min(Gd.lamAx) | Lam > max(Gd.lamAx) | Om < min(Gd.omAx) | Om > max(Gd.omAx);
clamp = mean(out);
Lam = min(max(Lam, min(Gd.lamAx)), max(Gd.lamAx)); Om = min(max(Om, min(Gd.omAx)), max(Gd.omAx));
end

function X = drawInputs(N, famL, parL, limL, seven, Kf)
X.L   = truncSample(N, limL, famL, parL);
X.b0  = truncSample(N, [100 400],   'lognormal', [log(200) 0.35]);
X.Kni = truncSample(N, [0.02 0.20], 'lognormal', [log(0.08) 0.40]);
X.sig = truncSample(N, [0 30],      'normal',    [15 5]);
if seven
  X.gc = 0.005 + (0.06 - 0.005)*rand(N,1);
  X.kap = exp(Kf(1) + Kf(2)*randn(N,1));
  X.phif = 0.01 + 0.02*rand(N,1);
else
  X.gc = 0.03*ones(N,1); X.kap = ones(N,1); X.phif = 0.02*ones(N,1);
end
end

function x = truncSample(N, lim, type, par)
g = linspace(lim(1), lim(2), 20001).';
switch lower(type)
  case 'lognormal',   f = exp(-0.5*((log(g)-par(1))/par(2)).^2)./g;
  case 'normal',      f = exp(-0.5*((g-par(1))/par(2)).^2);
  case 'exponential', f = exp(-g/par(1));
  case 'gamma',       f = g.^(par(1)-1).*exp(-g/par(2));
  case 'powerlaw',    f = g.^(-par(1));
  case 'uniform',     f = ones(size(g));
  otherwise, error('unknown density %s', type);
end
Fc = cumtrapz(g, f); Fc = Fc/Fc(end);
[Fu, iu] = unique(Fc);
x = interp1(Fu, g(iu), rand(N,1), 'linear');
end

function s = stats(y)
s = struct('mean',mean(y),'sd',std(y),'P',quantile(y,[0.1 0.5 0.9]));
end

function S = firstOrder(y, X)
% first-order variance shares by conditional means in 100 equal-count bins
nb = 100; N = numel(y); vy = var(y); S = zeros(1,size(X,2));
for i = 1:size(X,2)
  [~, o] = sort(X(:,i)); ys = y(o);
  m = floor(N/nb); cm = mean(reshape(ys(1:m*nb), m, nb), 1);
  S(i) = var(cm, 1)/vy;
end
end
