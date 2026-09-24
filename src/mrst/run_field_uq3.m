function run_field_uq3(stage)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% FIELD-SCALE UNCERTAINTY QUANTIFICATION OVER THE FRACTURE STATISTICS,
% IN THE REDUCED COORDINATES THE FORWARD MAP ACTUALLY DEPENDS ON.
%
% The submitted article reports a low-rank uncertainty quantification that
% compresses an algebraic surface and then averages the same grid two ways, so
% the two estimators agree to 2e-8 by construction, the quantity of interest is
% a dimensionless uptake rather than a recovery, and the uncertain inputs are a
% saturation and a stress rather than fracture statistics. This script replaces
% it with a campaign of full field-scale MINC runs over the fracture statistics.
%
% An exact reduction found while building it, and verified numerically to all
% printed digits: the Barton-Bandis closure ratio is
%
%     b(sigma')/b0 = 1 - sigma'/(K_ni b0 + sigma'/vmRatio),
%
% so the aperture ratio, and with it the cubic-law permeability ratio and the
% fracture porosity, depend on the initial aperture and the initial normal
% stiffness ONLY through the product K_ni b0, which has units of stress and is
% the characteristic closure stress S* of the joint. The absolute fracture
% permeability drops out as well, because under rate control a uniform
% permeability multiplier scales the pressure field and leaves the flux field
% unchanged. The field recovery is therefore a function of three variables:
%
%     L (spacing),   S* = K_ni b0 (characteristic closure stress),   sigma'.
%
% Three (b0, K_ni) pairs with S* = 16 MPa gave recovery 0.22174904 with a spread
% of exactly zero. This is why aperture and stiffness each show a first-order
% variance index of zero: separately they are not identifiable from the field
% response, only their product is.
%
% The Monte Carlo reference still samples b0 and K_ni separately from their own
% priors, so the reduction is exercised rather than assumed, and the surrogate
% is queried in the reduced coordinates.
%
% Stages: 'grid', 'mc', 'analyse', or 'all'. Each saves its own file.

if nargin < 1 || isempty(stage), stage = 'all'; end

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end

% ---------------- reduced axes ----------------
ax = cell(1,3);
ax{1} = logspace(log10(2), log10(20), 9).';        % L     [m]
ax{2} = logspace(log10(2), log10(80), 7).';        % S*    [MPa] = K_ni b0
ax{3} = linspace(0, 30, 5).';                      % sig'  [MPa]
names = {'spacing L [m]','closure stress S* = Kni b0 [MPa]','effective stress [MPa]'};
n = cellfun(@numel, ax);
PVI_TARGET = 3.5;                                  % the horizon of the published run
B0_REF = 200;                                      % any b0 realizes S* with Kni = S*/b0

% Priors in the PHYSICAL variables. The lognormal shapes are a modelling choice:
% Bonnet et al. (2001, doi:10.1029/1999RG000074) report fracture spacing as
% exponential where spacing is random, lognormal for a Kolmogorov process, power
% law for fractal networks and gamma for a finite correlation length, so no
% single family is the geological truth. The prior sensitivity is therefore
% reported in the analysis stage, which costs one contraction per family.
pri.L   = {'lognormal', [log(6)   0.50]};
pri.b0  = {'lognormal', [log(200) 0.35]};
pri.Kni = {'lognormal', [log(0.08) 0.40]};
pri.sig = {'normal',    [15 5]};
% product of two lognormals is lognormal, median 16 MPa, sigma sqrt(.35^2+.40^2)
pri.S   = {'lognormal', [log(200*0.08) sqrt(0.35^2+0.40^2)]};

spec = loadSpectrum();

% ---------------- grid ----------------
if any(strcmpi(stage,{'grid','all'}))
  N = prod(n);
  fprintf('=== GRID: %d field runs on a %s grid in (L, S*, sigma) ===\n', N, mat2str(n));
  Pl = cell(N,1);
  for q = 1:N
    [i1,i2,i3] = ind2sub(n, q);
    Pl{q} = struct('L',ax{1}(i1),'b0',B0_REF,'Kni',ax{2}(i2)/B0_REF, ...
                   'sigEff',ax{3}(i3),'PVI',PVI_TARGET,'mode','multirate','spec',spec);
  end
  [recG, btG, okG, tG, nsG] = runBatch(Pl);
  Ygrid = reshape(recG, n); Bgrid = reshape(btG, n);
  save('-v7','results/uq3_grid.mat','Ygrid','Bgrid','ax','n','names','pri', ...
       'PVI_TARGET','okG','tG','nsG','B0_REF');
  fprintf('grid done, %d of %d valid, %.1f s per run on average, %d sub-steps at most\n', ...
          sum(okG), N, mean(tG), max(nsG));
end

% ---------------- Monte Carlo in the physical variables ----------------
if any(strcmpi(stage,{'mc','all'}))
  Nmc = 250; rng(20260918);
  L  = samplePrior(Nmc, [2 20],   pri.L{1},   pri.L{2});
  b0 = samplePrior(Nmc, [100 400], pri.b0{1},  pri.b0{2});
  Kn = samplePrior(Nmc, [0.02 0.20], pri.Kni{1}, pri.Kni{2});
  sg = samplePrior(Nmc, [0 30],   pri.sig{1}, pri.sig{2});
  Sst = Kn.*b0;
  keep = Sst >= min(ax{2}) & Sst <= max(ax{2});     % stay inside the surrogate box
  fprintf('=== MONTE CARLO: %d samples, %d inside the S* box, run twice ===\n', Nmc, sum(keep));
  L = L(keep); b0 = b0(keep); Kn = Kn(keep); sg = sg(keep); Sst = Sst(keep);
  M = numel(L);
  Pm = cell(2*M,1);
  for q = 1:M
    Pm{q} = struct('L',L(q),'b0',b0(q),'Kni',Kn(q),'sigEff',sg(q), ...
                   'PVI',PVI_TARGET,'mode','multirate','spec',spec);
    Pm{M+q} = Pm{q}; Pm{M+q}.mode = 'singlerate';
  end
  [recM, btM, okM, tM, nsM] = runBatch(Pm);
  X = [L(:) Sst(:) sg(:)];
  Ymc = recM(1:M); Ymc_sr = recM(M+1:end);
  Bmc = btM(1:M);  Bmc_sr = btM(M+1:end);
  save('-v7','results/uq3_mc.mat','X','L','b0','Kn','sg','Sst','Ymc','Ymc_sr', ...
       'Bmc','Bmc_sr','okM','tM','nsM','M');
  fprintf('Monte Carlo done, %d of %d valid, %.1f s per run on average\n', sum(okM), 2*M, mean(tM));
end

% ---------------- analysis ----------------
if any(strcmpi(stage,{'analyse','all'}))
  Sg = load('results/uq3_grid.mat'); Sm = load('results/uq3_mc.mat');
  Y = Sg.Ygrid; ax = Sg.ax; n = Sg.n; names = Sg.names; pri = Sg.pri;
  X = Sm.X; Ymc = Sm.Ymc; Ymc_sr = Sm.Ymc_sr; M = Sm.M;

  fprintf('\ngrid %s, %d runs, recovery from %.4f to %.4f of oil in place\n', ...
          mat2str(n), numel(Y), min(Y(:)), max(Y(:)));

  fprintf('\n=== TENSOR-TRAIN RANK AGAINST PRESCRIBED TOLERANCE ===\n');
  fprintf('%9s %12s %10s %12s %12s %12s\n','tol','ranks','TT params','grid points','compression','realized err');
  tolList = [1e-1 1e-2 1e-3 1e-4 1e-6 1e-8];
  TT = struct([]);
  for i = 1:numel(tolList)
    [G, rk, err] = ttsvd_nd(Y, tolList(i));
    npar = sum(cellfun(@numel, G));
    TT(i).tol = tolList(i); TT(i).G = G; TT(i).ranks = rk; TT(i).err = err; TT(i).npar = npar;
    fprintf('%9.0e %12s %10d %12d %11.1fx %12.2e\n', ...
            tolList(i), mat2str(rk), npar, numel(Y), numel(Y)/npar, err);
  end

  fprintf('\n=== SURROGATE ERROR AT %d INDEPENDENT MONTE CARLO POINTS ===\n', M);
  % The error is reported as a bias and a scatter as well as a root mean square,
  % because interpolating a convex response between grid nodes leaves a
  % systematic offset rather than noise, and a single figure would hide that.
  fprintf('%9s %12s %12s %12s %12s %12s %12s\n', ...
          'tol','RMS err','bias','scatter','max err','p95 err','RMS / sd(Y)');
  sdY = std(Ymc);
  for i = 1:numel(tolList)
    ys = ttEval(TT(i).G, ax, X);
    e = ys - Ymc;
    TT(i).rms = sqrt(mean(e.^2)); TT(i).maxe = max(abs(e)); TT(i).p95 = quantile(abs(e),0.95);
    TT(i).bias = mean(e); TT(i).scatter = std(e);
    fprintf('%9.0e %12.4e %12.4e %12.4e %12.4e %12.4e %12.4f\n', tolList(i), TT(i).rms, ...
            TT(i).bias, TT(i).scatter, TT(i).maxe, TT(i).p95, TT(i).rms/sdY);
  end
  fprintf('standard deviation of the Monte Carlo recovery: %.4f\n', sdY);

  % prior weights on the reduced axes
  w = {quadW(ax{1}, pri.L{1}, pri.L{2}), quadW(ax{2}, pri.S{1}, pri.S{2}), ...
       quadW(ax{3}, pri.sig{1}, pri.sig{2})};

  iRef = find([TT.tol]==1e-4,1); if isempty(iRef), iRef = numel(TT); end
  mTT = contractTT(TT(iRef).G, w);
  mGrid = contractAll(Y, w);
  vGrid = contractAll(Y.^2, w) - mGrid^2;
  B = 2000; bm = zeros(B,1);
  rng(20260919);                       % so the interval is reproducible
  for q = 1:B, bm(q) = mean(Ymc(randi(M,M,1))); end
  ci = quantile(bm,[0.025 0.975]);
  fprintf('\n=== MEAN RECOVERY: SURROGATE CONTRACTION AGAINST MONTE CARLO ===\n');
  fprintf('tensor train at tol %.0e : %.5f\n', TT(iRef).tol, mTT);
  fprintf('exact grid quadrature    : %.5f   sd %.5f\n', mGrid, sqrt(max(vGrid,0)));
  fprintf('Monte Carlo (%d runs)   : %.5f   sd %.5f   bootstrap 95%% CI [%.5f, %.5f]\n', ...
          M, mean(Ymc), std(Ymc), ci(1), ci(2));
  fprintf('surrogate mean inside the Monte Carlo CI: %d\n', mTT>=ci(1) && mTT<=ci(2));
  fprintf('cost: %d field runs once for the surrogate, then one contraction per prior;\n', numel(Y));
  fprintf('      %d field runs for each Monte Carlo prior\n', M);

  fprintf('\n=== FIRST-ORDER VARIANCE DECOMPOSITION ===\n');
  S1 = zeros(3,1);
  for k = 1:3
    Mk = Y;
    for j = 3:-1:1
      if j == k, continue; end
      Mk = contractAxis(Mk, w{j}, j);
    end
    cm = Mk(:);
    S1(k) = (sum(w{k}(:).*cm.^2) - mGrid^2)/vGrid;
    fprintf('%-34s S1 = %7.4f   conditional mean %.4f to %.4f\n', names{k}, S1(k), min(cm), max(cm));
  end
  fprintf('%-34s      %7.4f\n','sum of first order', sum(S1));
  fprintf('%-34s      %7.4f\n','interaction residual', 1-sum(S1));

  fprintf('\n=== PRIOR SENSITIVITY, ONE CONTRACTION EACH, NO NEW RUNS ===\n');
  fprintf('%-34s %8s %8s %8s %8s %8s\n','prior on the spacing','mean','sd','P10','P50','P90');
  fams = { 'lognormal, median 6 m', {'lognormal',[log(6) 0.50]}
           'negative exponential, mean 6 m', {'exponential',[6 0]}
           'gamma, shape 2 scale 3', {'gamma',[2 3]}
           'power law, exponent 2', {'powerlaw',[2 0]}
           'power law, exponent 3', {'powerlaw',[3 0]}
           'uniform on 2 to 20 m', {'uniform',[0 0]} };
  PR = struct([]);
  for i = 1:size(fams,1)
    wi = w; wi{1} = quadW(ax{1}, fams{i,2}{1}, fams{i,2}{2});
    [mm, ss, pp] = momentsQuantiles(Y, wi);
    fprintf('%-34s %8.4f %8.4f %8.4f %8.4f %8.4f\n', fams{i,1}, mm, ss, pp(1), pp(2), pp(3));
    PR(i).name = fams{i,1}; PR(i).mean = mm; PR(i).sd = ss; PR(i).P = pp;
  end
  mm = [PR.mean];
  fprintf('spread of the mean over the six spacing priors: %.4f (P90 minus P10 of the reference: %.4f)\n', ...
          max(mm)-min(mm), PR(1).P(3)-PR(1).P(1));

  fprintf('\n=== THE CENTRAL CLAIM: DOES THE OPERATOR NARROW THE FORECAST ? ===\n');
  gap = 100*(Ymc_sr - Ymc);
  fprintf('multirate correction: mean %.2f, P10 %.2f, P50 %.2f, P90 %.2f %%OOIP, min %.2f, max %.2f\n', ...
          mean(gap), quantile(gap,0.1), quantile(gap,0.5), quantile(gap,0.9), min(gap), max(gap));
  fprintf('recovery sd: single-rate %.4f, multirate %.4f, ratio %.3f\n', ...
          std(Ymc_sr), std(Ymc), std(Ymc)/std(Ymc_sr));
  fprintf('recovery P10 to P90 band: single-rate %.4f, multirate %.4f\n', ...
          quantile(Ymc_sr,0.9)-quantile(Ymc_sr,0.1), quantile(Ymc,0.9)-quantile(Ymc,0.1));

  A = struct('TT',TT,'mTT',mTT,'mGrid',mGrid,'sdGrid',sqrt(max(vGrid,0)), ...
             'mMC',mean(Ymc),'sdMC',std(Ymc),'ciMC',ci,'S1',S1,'PR',PR,'gap',gap, ...
             'ax',{ax},'names',{names},'w',{w},'tolList',tolList);
  save('-v7','results/uq3_analysis.mat','A');
  fprintf('\nSaved: uq3_analysis.mat\n');
end
end

% ================================================================ helpers
function spec = loadSpectrum()
S = load('results/res_fit.mat'); O = S.O; st = O.store(2);
alN = O.alpha; c = st.c; keep = c > 1e-6;
spec = struct('alN', alN(keep), 'b', c(keep)/sum(c(keep)), 'ab', st.ab);
end

function [rec, bt, ok, tel, nsub] = runBatch(Pl)
N = numel(Pl);
rec = nan(N,1); bt = nan(N,1); ok = false(N,1); tel = zeros(N,1); nsub = zeros(N,1);
r = mrst_root();
pool = gcp('nocreate');
if isempty(pool), pool = parpool('Processes', 3); end
fprintf('parallel pool: %d workers\n', pool.NumWorkers);
t0 = tic;
parfor q = 1:N
  initWorker(r);
  tq = tic;
  try
    o = mincFieldEval(Pl{q});
    rec(q) = o.recovery; bt(q) = o.bt_PVI; nsub(q) = o.nsub; ok(q) = isfinite(o.recovery);
  catch ME
    fprintf('run %d failed: %s\n', q, ME.message);
  end
  tel(q) = toc(tq);
end
fprintf('%d runs in %.1f min wall clock\n', N, toc(t0)/60);
end

function initWorker(r)
persistent done
if isempty(done)
  run(fullfile(r,'startup.m'));
  mrstModule add ad-core ad-props ad-blackoil incomp
  done = true;
end
end

function w = quadW(nodes, type, par)
nodes = nodes(:);
switch lower(type)
  case 'lognormal',   f = exp(-0.5*((log(nodes)-par(1))/par(2)).^2)./nodes;
  case 'normal',      f = exp(-0.5*((nodes-par(1))/par(2)).^2);
  case 'exponential', f = exp(-nodes/par(1));
  case 'gamma',       f = nodes.^(par(1)-1).*exp(-nodes/par(2));
  case 'powerlaw',    f = nodes.^(-par(1));
  case 'uniform',     f = ones(size(nodes));
  otherwise, error('unknown prior %s', type);
end
h = zeros(size(nodes));
h(1) = (nodes(2)-nodes(1))/2; h(end) = (nodes(end)-nodes(end-1))/2;
for i = 2:numel(nodes)-1, h(i) = (nodes(i+1)-nodes(i-1))/2; end
w = f.*h; w = w/sum(w);
end

function x = samplePrior(N, rng2, type, par)
g = linspace(rng2(1), rng2(2), 4001).';
switch lower(type)
  case 'lognormal', f = exp(-0.5*((log(g)-par(1))/par(2)).^2)./g;
  case 'normal',    f = exp(-0.5*((g-par(1))/par(2)).^2);
  case 'uniform',   f = ones(size(g));
end
F = cumsum(f); F = F/F(end);
[Fu,iu] = unique(F);
x = interp1(Fu, g(iu), rand(N,1), 'linear', 'extrap');
x = min(max(x, rng2(1)), rng2(2));
end

function m = contractTT(G, w)
M = 1;
for k = 1:numel(G)
  Gk = G{k}; rkm = size(Gk,1); nk = size(Gk,2); rk = size(Gk,3);
  T = reshape(permute(Gk,[2 1 3]), nk, rkm*rk);
  M = M*reshape(w{k}(:).'*T, rkm, rk);
end
m = M;
end

function m = contractAll(Y, w)
m = Y;
for k = numel(w):-1:1
  m = contractAxis(m, w{k}, k);
end
end

function out = contractAxis(T, wk, k)
sz = size(T); d = numel(sz);
perm = [k, setdiff(1:d, k)];
Tp = reshape(permute(T, perm), sz(k), []);
out = reshape(wk(:).'*Tp, [sz(perm(2:end)), 1]);
end

function [m, sd, p] = momentsQuantiles(Y, w)
W = w{1};
for k = 2:numel(w)
  W = reshape(W(:)*w{k}(:).', [], 1);
end
y = Y(:);
m = sum(W.*y);
sd = sqrt(max(sum(W.*(y-m).^2),0));
[ys,idx] = sort(y); cw = cumsum(W(idx));
qs = [0.10 0.50 0.90]; p = zeros(1,3);
for j = 1:3
  i1 = find(cw >= qs(j), 1);
  p(j) = ys(max(i1,1));
end
end
