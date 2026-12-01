function run_uq_surface(stage)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% THE SECTOR RESPONSE AS A FUNCTION OF TWO DIMENSIONLESS GROUPS.
%
% In the slab sector the recovery at a fixed number of pore volumes injected
% depends on the uncertain inputs only through
%
%   omega  = fracture pore volume / total pore volume        (storativity ratio)
%   Lambda = (total pore volume / injection rate) / tau_eff  (interporosity number)
%
% with tau_eff = t_c(L) exp(gc sigma') / kappa the effective block time. The
% spacing L, the compaction modulus gc and the calibration factor kappa enter
% Lambda only; the aperture b0, the normal stiffness Kni, the effective stress
% and the fracture porosity enter omega through the closed fracture porosity,
% and the stress enters both. The fracture permeability drops out because the
% sector is rate controlled and incompressible.
%
%   'reduce'   checks the reduction: sets of physical inputs with the same
%              (Lambda, omega) must give the same recovery
%   'grid'     the recovery of the three closures on a grid of 28 x 7 nodes
%   'mc'       300 samples of the seven physical inputs run directly, to
%              measure the error of interpolating the grid
%   'supply'   the grid once more with the kernel in the supply form, multirate
%              and single rate, and 100 direct runs (not part of 'all')
%
% The statistics are computed by run_uq_analysis, which needs no further run.
% Needs MRST. Writes results/uq_surface_*.mat.

if nargin < 1 || isempty(stage), stage = 'all'; end
pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
r = mrst_root(); run(fullfile(r,'startup.m'));
mrstModule add ad-core ad-props ad-blackoil incomp
doAll = strcmpi(stage,'all');
closures = {'multirate','singlerate','shells'};
PHIM = 0.12; Q = 20; VB = 210*210*1; PVI = 3.5;
spec = loadSpectrum();

if doAll || strcmpi(stage,'reduce')
  fprintf('=== the two-group reduction ===\n');
  % a reference point and four other input sets mapped to the same groups
  ref = struct('L',6,'b0',200,'Kni',0.08,'sigEff',15,'gc',0.03,'kappa',1,'phif',0.02,'Qinj',20);
  o0 = mincFieldEval(setPVI(ref, PVI));
  alt = { struct('L',6,'b0',400,'Kni',0.04,'sigEff',15,'gc',0.03,'kappa',1,'phif',0.02,'Qinj',20)   % same Kni*b0
          struct('L',3,'b0',200,'Kni',0.08,'sigEff',15,'gc',0.03,'kappa',0.25,'phif',0.02,'Qinj',20) % L and kappa
          struct('L',6,'b0',200,'Kni',0.08,'sigEff',15,'gc',0.06,'kappa',exp(0.03*15),'phif',0.02,'Qinj',20) % gc and kappa
          struct('L',6,'b0',200,'Kni',0.08,'sigEff',15,'gc',0.03,'kappa',2,'phif',0.02,'Qinj',40) }; % rate and kappa
  RD = struct('ref', o0.recovery, 'alt', zeros(numel(alt),1));
  fprintf('reference: Lambda %.6f, omega %.6f, recovery %.10f\n', o0.Lambda, o0.omega, o0.recovery);
  for i = 1:numel(alt)
    o = mincFieldEval(setPVI(alt{i}, PVI));
    RD.alt(i) = o.recovery;
    fprintf('set %d   : Lambda %.6f, omega %.6f, recovery %.10f, difference %.1e\n', i, o.Lambda, o.omega, o.recovery, o.recovery - o0.recovery);
  end
  % and a set with the same Lambda and omega reached through the porosities
  a = struct('tauDays', o0.tauEff_days*1.5, 'phifEff', o0.phif*1.5, 'phim', PHIM*1.5, 'Qinj', 20);
  o = mincFieldEval(setPVI(a, PVI));
  RD.poro = o.recovery;
  fprintf('porosities x 1.5, block time x 1.5: Lambda %.6f, omega %.6f, recovery %.10f, difference %.1e\n', ...
          o.Lambda, o.omega, o.recovery, o.recovery - o0.recovery);
  save('-v7','results/uq_surface_reduce.mat','RD');
end

if doAll || strcmpi(stage,'grid')
  lamAx = logspace(-2.6, 2.8, 28).';
  omAx  = [0.02 0.03 0.045 0.07 0.10 0.143 0.20].';
  nl = numel(lamAx); no = numel(omAx);
  fprintf('=== grid: %d x %d nodes, %d closures ===\n', nl, no, numel(closures));
  Y = nan(nl, no, numel(closures)); BT = Y; tel = Y;
  t0 = tic;
  for ic = 1:numel(closures)
    for io = no:-1:1                                  % cheap columns first
      om = omAx(io); phif = PHIM*om/(1-om); PVtot = (phif + PHIM)*VB;
      for il = 1:nl
        tau = PVtot/(Q*lamAx(il));
        tq = tic;
        o = mincFieldEval(struct('mode',closures{ic},'tauDays',tau,'phifEff',phif,'PVI',PVI,'spec',spec));
        Y(il,io,ic) = o.recovery; BT(il,io,ic) = o.bt_PVI; tel(il,io,ic) = toc(tq);
      end
      save('-v7','results/uq_surface_grid.mat','Y','BT','tel','lamAx','omAx','closures','PVI');
      fprintf('%-10s omega %.3f done, %.1f min so far\n', closures{ic}, om, toc(t0)/60);
    end
  end
  fprintf('grid finished, %d runs in %.1f min\n', nl*no*numel(closures), toc(t0)/60);
end

if doAll || strcmpi(stage,'mc')
  N = 300; rng(20261201);
  X.L    = truncSample(N, [1 40],      'lognormal', [log(6) 0.50]);
  X.b0   = truncSample(N, [100 400],   'lognormal', [log(200) 0.35]);
  X.Kni  = truncSample(N, [0.02 0.20], 'lognormal', [log(0.08) 0.40]);
  X.sig  = truncSample(N, [0 30],      'normal',    [15 5]);
  X.gc   = 0.005 + (0.06 - 0.005)*rand(N,1);
  X.kap  = truncSample(N, [0.4 2.5],   'lognormal', [0 0.35]);
  X.phif = 0.01 + 0.02*rand(N,1);
  fprintf('=== Monte Carlo: %d samples of seven inputs, run directly ===\n', N);
  Ymc = nan(N, numel(closures)); Lam = nan(N,1); Om = nan(N,1);
  nRun = [N N 100];                                   % shells on the first hundred
  t0 = tic;
  for ic = 1:numel(closures)
    for q = 1:nRun(ic)
      o = mincFieldEval(struct('mode',closures{ic},'L',X.L(q),'b0',X.b0(q),'Kni',X.Kni(q), ...
            'sigEff',X.sig(q),'gc',X.gc(q),'kappa',X.kap(q),'phif',X.phif(q),'PVI',PVI,'spec',spec));
      Ymc(q,ic) = o.recovery; Lam(q) = o.Lambda; Om(q) = o.omega;
      if mod(q,50) == 0
        save('-v7','results/uq_surface_mc.mat','X','Ymc','Lam','Om','closures','nRun');
        fprintf('%-10s %d of %d, %.1f min so far\n', closures{ic}, q, nRun(ic), toc(t0)/60);
      end
    end
  end
  save('-v7','results/uq_surface_mc.mat','X','Ymc','Lam','Om','closures','nRun');
  fprintf('Monte Carlo finished in %.1f min\n', toc(t0)/60);
end
if strcmpi(stage,'gridsupply') || strcmpi(stage,'supply')
  % the same grid for the kernel in the supply form, multirate and single rate
  lamAx = logspace(-2.6, 2.8, 28).';
  omAx  = [0.02 0.03 0.045 0.07 0.10 0.143 0.20].';
  cls = {'multirate','singlerate'};
  nl = numel(lamAx); no = numel(omAx);
  fprintf('=== grid, supply form: %d x %d nodes, %d closures ===\n', nl, no, numel(cls));
  Ys = nan(nl, no, numel(cls)); t0 = tic;
  for ic = 1:numel(cls)
    for io = no:-1:1
      om = omAx(io); phif = PHIM*om/(1-om); PVtot = (phif + PHIM)*VB;
      for il = 1:nl
        tau = PVtot/(Q*lamAx(il));
        o = mincFieldEval(struct('mode',cls{ic},'forcing','supply','tauDays',tau,'phifEff',phif,'PVI',PVI,'spec',spec));
        Ys(il,io,ic) = o.recovery;
      end
      save('-v7','results/uq_surface_grid_supply.mat','Ys','lamAx','omAx','cls','PVI');
      fprintf('%-10s omega %.3f done, %.1f min so far\n', cls{ic}, om, toc(t0)/60);
    end
  end
  % the reduction holds for this form as well: two input sets with the same groups
  a = mincFieldEval(struct('mode','multirate','forcing','supply','L',6,'sigEff',15,'PVI',PVI));
  b = mincFieldEval(struct('mode','multirate','forcing','supply','L',3,'kappa',0.25,'sigEff',15,'PVI',PVI));
  fprintf('reduction, supply form: recovery %.10f and %.10f, difference %.1e\n', a.recovery, b.recovery, b.recovery - a.recovery);
  % direct runs at the first hundred Monte Carlo samples, to measure the interpolation error
  if exist('results/uq_surface_mc.mat','file')
    M = load('results/uq_surface_mc.mat'); X = M.X; n = 100; Ysmc = nan(n,1);
    for q = 1:n
      o = mincFieldEval(struct('mode','multirate','forcing','supply','L',X.L(q),'b0',X.b0(q),'Kni',X.Kni(q), ...
            'sigEff',X.sig(q),'gc',X.gc(q),'kappa',X.kap(q),'phif',X.phif(q),'PVI',PVI,'spec',spec));
      Ysmc(q) = o.recovery;
    end
    save('-v7','results/uq_surface_grid_supply.mat','Ys','lamAx','omAx','cls','PVI','Ysmc');
    fprintf('direct runs at %d samples done, %.1f min so far\n', n, toc(t0)/60);
  end
end
fprintf('\nrun_uq_surface(%s) finished\n', stage);
end

function P = setPVI(P, PVI)
P.PVI = PVI;
end

function x = truncSample(N, lim, type, par)
% inverse-transform sampling of a density truncated to lim
g = linspace(lim(1), lim(2), 20001).';
switch lower(type)
  case 'lognormal', f = exp(-0.5*((log(g)-par(1))/par(2)).^2)./g;
  case 'normal',    f = exp(-0.5*((g-par(1))/par(2)).^2);
  otherwise, error('unknown density %s', type);
end
F = cumtrapz(g, f); F = F/F(end);
[Fu, iu] = unique(F);
x = interp1(Fu, g(iu), rand(N,1), 'linear');
end
