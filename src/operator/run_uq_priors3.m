function run_uq_priors3()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% The reserves distribution under the six spacing priors, by sampling each
% prior through the tensor-train surrogate.
%
% The analysis stage of run_field_uq3 reads the percentiles off a weighted
% distribution over the 315 grid values, which is a step function: its P10,
% P50 and P90 can only be grid values, and the same value turns up as a
% percentile under different priors. The means from that stage are exact
% quadrature and are unaffected. Here each prior is sampled in the physical
% variables, exactly as the 250-run Monte Carlo reference was, and every
% sample is evaluated by the surrogate at the selected tolerance, so the
% percentiles are those of a continuous distribution. The reference prior is
% then checked against the 250 field runs it describes.
%
% Needs results/uq3_grid.mat, results/uq3_mc.mat and results/uq3_analysis.mat.
% No MRST. Writes results/uq3_priors.mat.

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));

Gd = load('results/uq3_grid.mat');
Mc = load('results/uq3_mc.mat');
An = load('results/uq3_analysis.mat'); A = An.A;
ax = Gd.ax; pri = Gd.pri;
iSel = find([A.TT.tol] == 1e-4, 1);
G = A.TT(iSel).G;

N = 50000;
rng(20260923);

% the non-spacing axes are drawn as in the Monte Carlo reference: b0 and K_ni
% from their own priors, their product kept inside the surrogate's S* range,
% and the effective stress from its truncated normal
[Sst, sig] = drawOtherAxes(N, pri, ax);

fams = { 'lognormal, median 6 m',          'lognormal',   [log(6) 0.50]
         'negative exponential, mean 6 m', 'exponential', [6 0]
         'gamma, shape 2, scale 3',        'gamma',       [2 3]
         'power law, exponent 2',          'powerlaw',    [2 0]
         'power law, exponent 3',          'powerlaw',    [3 0]
         'uniform on 2 to 20 m',           'uniform',     [0 0] };

fprintf('=== RESERVES DISTRIBUTION UNDER SIX SPACING PRIORS, %d SURROGATE SAMPLES EACH ===\n', N);
fprintf('%-32s %8s %8s %8s %8s %8s %9s %9s\n', 'prior on the spacing', 'mean', 'sd', ...
        'P10', 'P50', 'P90', 'P90-P10', 'se(mean)');
P = struct([]);
t0 = tic;
for i = 1:size(fams,1)
  L = sampleSpacing(N, [min(ax{1}) max(ax{1})], fams{i,2}, fams{i,3});
  y = ttEval(G, ax, [L Sst sig]);
  q = quantile(y, [0.10 0.50 0.90]);
  P(i).name = fams{i,1}; P(i).mean = mean(y); P(i).sd = std(y); P(i).P = q; %#ok<AGROW>
  P(i).cdfx = quantile(y, linspace(0.001, 0.999, 999)).';                  %#ok<AGROW>
  fprintf('%-32s %8.4f %8.4f %8.4f %8.4f %8.4f %9.4f %9.5f\n', fams{i,1}, P(i).mean, ...
          P(i).sd, q(1), q(2), q(3), q(3)-q(1), P(i).sd/sqrt(N));
end
fprintf('evaluation time %.1f s\n', toc(t0));

mm = [P.mean];
fprintf('\nspread of the mean over the six priors: %.4f (from %.4f to %.4f)\n', ...
        max(mm)-min(mm), min(mm), max(mm));
fprintf('P90 minus P10 of the reference prior: %.4f\n', P(1).P(3)-P(1).P(1));
bands = arrayfun(@(p) p.P(3)-p.P(1), P);
fprintf('P90 minus P10 over the six priors: from %.4f to %.4f\n', min(bands), max(bands));

% the reference prior against the 250 field runs it was drawn to describe
ymc = Mc.Ymc(:);
qmc = quantile(ymc, [0.10 0.50 0.90]);
fprintf('\n=== REFERENCE PRIOR: SURROGATE SAMPLES AGAINST THE %d FIELD RUNS ===\n', numel(ymc));
fprintf('%-22s %8s %8s %8s %8s %8s %9s\n', '', 'mean', 'sd', 'P10', 'P50', 'P90', 'P90-P10');
fprintf('%-22s %8.4f %8.4f %8.4f %8.4f %8.4f %9.4f\n', 'surrogate samples', P(1).mean, ...
        P(1).sd, P(1).P(1), P(1).P(2), P(1).P(3), P(1).P(3)-P(1).P(1));
fprintf('%-22s %8.4f %8.4f %8.4f %8.4f %8.4f %9.4f\n', 'field runs', mean(ymc), std(ymc), ...
        qmc(1), qmc(2), qmc(3), qmc(3)-qmc(1));
% how far 250 runs can pin those numbers down: bootstrap of the field runs
B = 4000; bs = zeros(B,3);
rng(20260924);
for b = 1:B
  yb = ymc(randi(numel(ymc), numel(ymc), 1));
  qb = quantile(yb, [0.10 0.90]);
  bs(b,:) = [mean(yb) std(yb) qb(2)-qb(1)];
end
fprintf('%-22s %8.4f %8.4f %26s %9.4f\n', 'bootstrap sd of those', std(bs(:,1)), std(bs(:,2)), '', std(bs(:,3)));
fprintf('surrogate minus field runs, in bootstrap sd: mean %.1f, sd %.1f, band %.1f\n', ...
        (P(1).mean-mean(ymc))/std(bs(:,1)), (P(1).sd-std(ymc))/std(bs(:,2)), ...
        ((P(1).P(3)-P(1).P(1))-(qmc(3)-qmc(1)))/std(bs(:,3)));

% the multirate correction over the same 250 field runs: what it depends on
gap = 100*(Mc.Ymc_sr(:) - Mc.Ymc(:));             % points of the oil in place
Xm = Mc.X;                                          % spacing, closure stress, effective stress
cL = corr(gap, log(Xm(:,1))); cS = corr(gap, Xm(:,2)); cG = corr(gap, Xm(:,3));
fprintf('\n=== THE MULTIRATE CORRECTION OVER THE %d FIELD RUNS ===\n', numel(gap));
fprintf('correlation with log spacing %.3f, with closure stress %.3f, with effective stress %.3f\n', cL, cS, cG);
fprintf('negative in %d of %d runs\n', sum(gap < 0), numel(gap));
fprintf('the deployment-case correction of 14.78 points sits at the %.0fth percentile\n', 100*mean(gap <= 14.78));

% the exact quadrature means of the analysis stage, for comparison
if isfield(A, 'PR')
  fprintf('\nquadrature means of the analysis stage: %s\n', mat2str([A.PR.mean], 5));
end

save('-v7', 'results/uq3_priors.mat', 'P', 'N');
fprintf('\nSaved: uq3_priors.mat\n');
end

% ================================================================ helpers
function [Sst, sig] = drawOtherAxes(N, pri, ax)
Sst = zeros(0,1);
while numel(Sst) < N
  b0 = sampleTrunc(2*N, [100 400],   'lognormal', pri.b0{2});
  Kn = sampleTrunc(2*N, [0.02 0.20], 'lognormal', pri.Kni{2});
  s = Kn.*b0;
  s = s(s >= min(ax{2}) & s <= max(ax{2}));
  Sst = [Sst; s]; %#ok<AGROW>
end
Sst = Sst(1:N);
sig = sampleTrunc(N, [min(ax{3}) max(ax{3})], 'normal', pri.sig{2});
end

function x = sampleSpacing(N, rng2, type, par)
x = sampleTrunc(N, rng2, type, par);
end

function x = sampleTrunc(N, rng2, type, par)
% inverse transform on a fine grid of the truncated density, as in the
% samplePrior of run_field_uq3, extended to the spacing families
g = linspace(rng2(1), rng2(2), 20001).';
switch lower(type)
  case 'lognormal',   f = exp(-0.5*((log(g)-par(1))/par(2)).^2)./g;
  case 'normal',      f = exp(-0.5*((g-par(1))/par(2)).^2);
  case 'exponential', f = exp(-g/par(1));
  case 'gamma',       f = g.^(par(1)-1).*exp(-g/par(2));
  case 'powerlaw',    f = g.^(-par(1));
  case 'uniform',     f = ones(size(g));
  otherwise, error('unknown prior %s', type);
end
F = cumtrapz(g, f); F = F/F(end);
[Fu, iu] = unique(F);
x = interp1(Fu, g(iu), rand(N,1), 'linear');
x = min(max(x, rng2(1)), rng2(2));
end
