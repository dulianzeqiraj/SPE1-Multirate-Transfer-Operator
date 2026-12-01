function run_validation_suite(stage)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% THE CALIBRATED KERNEL AGAINST RESOLVED CASES IT WAS NOT FITTED ON.
%
% The spectrum of res_fit.mat is frozen. Every case below differs from the
% calibration run in rock, fluid, capillary regime, geometry or forcing, and is
% predicted in two ways, by the multirate spectrum and by the single rate
% calibrated on the same curve:
%
%   0 parameters   the frozen closure with the capillary time of the case,
%                  t_c = phi (Seq - Swc) sqrt(mu_w mu_o) L_c^2 / (k Pe),
%                  computed from its rock and fluid properties
%   1 parameter    the same with one factor kappa on the time scale, fitted
%
%   'rock'      one-dimensional slabs: permeability, porosity, capillary
%               scale, viscosity ratio, Corey exponents, capillary shape,
%               mixed wettability, end points
%   'stress'    slabs whose permeability, porosity and capillary pressure
%               have been changed by an effective stress; the rates are
%               predicted from the stress law alone
%   'geometry'  a square block open on four faces
%   'forcing'   a block beside a fracture in which the water level rises, at
%               three rise times and two block heights, with the dry part of
%               the fracture face open to oil or closed. The slowest rise in
%               the tall block is left out: the resolved run needs time steps
%               of minutes and was stopped after a quarter of an hour
%   'dfm'       waterfloods along a resolved fracture band, where the fracture
%               saturation is not a level; besides the two predictions, each
%               form is calibrated on the early part of the series and scored
%               on the rest
%
% Needs MRST. Writes results/res_validation_<stage>.mat.

if nargin < 1 || isempty(stage), stage = 'all'; end
pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
r = mrst_root(); run(fullfile(r,'startup.m'));
mrstModule add ad-blackoil ad-core ad-props
spec = loadSpectrum();
doAll = strcmpi(stage,'all');
hdr = '%-40s %8s %9s %9s | %7s %8s %9s %9s\n';
row = '%-40s %8.4f %9.2e %9.2e | %7.3f %8.4f %9.2e %9.2e\n';
cols = {'case', 'R2 multi', 'rms multi', 'rms single', 'kappa', 'R2 multi', 'rms multi', 'rms single'};

if doAll || strcmpi(stage,'rock')
  cases = { 'calibration rock (check)',        struct()
            'permeability 0.1 mD',             struct('k',0.1)
            'permeability 10 mD',              struct('k',10)
            'porosity 0.25',                   struct('phi',0.25)
            'capillary scale 15 psi',          struct('Pe',15)
            'capillary scale 150 psi',         struct('Pe',150)
            'end points 0.2 and 0.25',         struct('Swc',0.2,'Sor',0.25)
            'oil viscosity 1 cP',              struct('muO',1)
            'oil viscosity 20 cP',             struct('muO',20)
            'water 0.5 cP, oil 2 cP',          struct('muW',0.5,'muO',2)
            'Corey exponents 3 and 3',         struct('nW',3,'nO',3)
            'Corey exponents 4 and 2',         struct('nW',4,'nO',2)
            'Corey exponents 1.5 and 3',       struct('nW',1.5,'nO',3)
            'capillary curve, power 3',        struct('pcShape','power','pcExp',3)
            'mixed-wet, zero at Se = 0.6',     struct('pcShape','mixed','SeZero',0.6)
            'mixed-wet, zero at Se = 0.3',     struct('pcShape','mixed','SeZero',0.3) };
  fprintf('=== ROCK AND FLUID, one-dimensional slab ===\n');
  fprintf('%-40s %28s | %36s\n', '', 'zero parameters', 'one parameter');
  fprintf(hdr, cols{:});
  A = struct([]);
  for i = 1:size(cases,1)
    Pc = cases{i,2}; Pc.N = 160;
    o = imbBlock1D(Pc);
    m = scoreCase(spec, o.tD, ones(size(o.tD)), o.rho);
    A(i).name = cases{i,1}; A(i).P = cases{i,2}; A(i).tD = o.tD; A(i).rho = o.rho; A(i).m = m; %#ok<*AGROW>
    A(i).Seq = o.Seq; A(i).tc_days = o.tc_days;
    fprintf(row, cases{i,1}, m.R2a, m.rmsA, m.rmsSa, m.kappa, m.R2b, m.rmsB, m.rmsSb);
    save('-v7','results/res_validation_rock.mat','A');
  end
  fprintf('points per curve: %d\n', numel(A(1).tD));
end

if doAll || strcmpi(stage,'stress')
  % The rock under an effective stress s [MPa]: permeability k0 exp(-gk s),
  % porosity phi0 exp(-gp s). The capillary scale either follows the Leverett
  % scaling, Pe0 sqrt((phi/phi0)/(k/k0)), or stays at Pe0. The stress law of
  % the rates then follows from the capillary time, with no further freedom:
  %   Leverett   rates x exp(-(gk - gp) s / 2)
  %   fixed Pe   rates x exp(-(gk - gp) s)
  gk = 0.06; gp = 0.002; k0 = 1; phi0 = 0.12; Pe0 = 50;
  fprintf('\n=== STRESS LAW OF THE RATES, gk = %.3f and gp = %.3f per MPa ===\n', gk, gp);
  fprintf('%-34s %8s %8s %8s | %10s %10s %9s %9s\n', 'case', 'k [mD]', 'phi', 'Pe [psi]', 'factor', 'predicted', 'R2', 'rms');
  o0 = imbBlock1D(struct('N',160));
  Sg = struct([]);
  for law = {'Leverett','fixed Pe'}
    for s = [10 20 30]
      k = k0*exp(-gk*s); phi = phi0*exp(-gp*s);
      if strcmp(law{1},'Leverett'), Pe = Pe0*sqrt((phi/phi0)/(k/k0)); gc = (gk - gp)/2; else, Pe = Pe0; gc = gk - gp; end
      o = imbBlock1D(struct('N',160,'k',k,'phi',phi,'Pe',Pe));
      fac = o0.tc/o.tc;                            % what the resolved rock gives
      pred = exp(-gc*s);                           % what the stress law gives
      tDlaw = o.t/(o0.tc/pred);                    % time in units of the capillary time the law predicts
      ya = kernelResponse(spec.alN, spec.b, tDlaw, ones(size(tDlaw)));
      R2 = 1 - sum((ya - o.rho).^2)/sum((o.rho - mean(o.rho)).^2); rms = sqrt(mean((ya - o.rho).^2));
      Sg(end+1).law = law{1}; Sg(end).sig = s; Sg(end).k = k; Sg(end).phi = phi; Sg(end).Pe = Pe;
      Sg(end).factor = fac; Sg(end).pred = pred; Sg(end).gc = gc; Sg(end).R2 = R2; Sg(end).rms = rms;
      fprintf('%-34s %8.4f %8.4f %8.2f | %10.6f %10.6f %9.6f %9.2e\n', sprintf('%s, %g MPa', law{1}, s), k, phi, Pe, fac, pred, R2, rms);
    end
  end
  fprintf('compaction modulus of the rates: %.4f per MPa with the Leverett scaling, %.4f with a fixed capillary scale\n', (gk-gp)/2, gk-gp);
  save('-v7','results/res_validation_stress.mat','Sg','gk','gp');
end

if doAll || strcmpi(stage,'geometry')
  fprintf('\n=== GEOMETRY, square block open on four faces ===\n');
  fprintf(hdr, cols{:});
  o = imbBlock2D(struct('mode','square','nx',48,'tDmax',400,'tD0',1e-5,'growth',1.08));
  tDsq = o.tD*2;                                   % L_c^2 = L^2/8, half of the slab value
  m = scoreCase(spec, tDsq, ones(size(tDsq)), o.rho);
  Gm = struct('name','square block, L_c^2 = L^2/8','tD',tDsq,'rho',o.rho,'m',m);
  fprintf(row, Gm.name, m.R2a, m.rmsA, m.rmsSa, m.kappa, m.R2b, m.rmsB, m.rmsSb);
  m2 = scoreCase(spec, o.tD, ones(size(o.tD)), o.rho);
  fprintf(row, 'the same with the slab length', m2.R2a, m2.rmsA, m2.rmsSa, m2.kappa, m2.R2b, m2.rmsB, m2.rmsSb);
  Gm.mSlab = m2;
  save('-v7','results/res_validation_geometry.mat','Gm');
end

if doAll || strcmpi(stage,'forcing')
  fprintf('\n=== FORCING, rising water level in the fracture ===\n');
  fprintf(hdr, cols{:});
  % rise time [t_c], block height [m], cells along the height, dry face
  runs = { 0.3,  4, 40, 'oil'
           3,    4, 40, 'oil'
           30,   4, 40, 'oil'
           0.3, 16, 80, 'oil'
           3,   16, 80, 'oil'
           3,    4, 40, 'closed'
           30,   4, 40, 'closed' };
  % cases already stored are kept, so that the stage can be resumed
  Fz = struct([]);
  if exist('results/res_validation_forcing.mat','file')
    S = load('results/res_validation_forcing.mat'); Fz = S.Fz;
    if ~isfield(Fz, 'dry'), Fz = struct([]); end
  end
  for i = 1:size(runs,1)
    T = runs{i,1};
    name = sprintf('rise %g t_c, height %g m, dry face %s', T, runs{i,2}, runs{i,4});
    j = []; if ~isempty(Fz), j = find(strcmp({Fz.name}, name), 1); end
    if isempty(j)
      try
        o = imbBlock2D(struct('mode','level','level',@(tD) min(tD/T,1),'tDcap',@(tD) capStep(tD, T), ...
                              'H',runs{i,2},'nz',runs{i,3},'dry',runs{i,4}));
      catch ME
        fprintf('%-40s the resolved run did not converge: %s\n', name, ME.message);
        continue;
      end
      m = scoreCase(spec, o.tD, o.u, o.rho);
      j = numel(Fz) + 1;
      Fz(j).name = name; Fz(j).T = T; Fz(j).H = runs{i,2}; Fz(j).dry = runs{i,4};
      Fz(j).tD = o.tD; Fz(j).u = o.u; Fz(j).rho = o.rho; Fz(j).m = m;
      save('-v7','results/res_validation_forcing.mat','Fz');
    end
    m = Fz(j).m;
    fprintf(row, Fz(j).name, m.R2a, m.rmsA, m.rmsSa, m.kappa, m.R2b, m.rmsB, m.rmsSb);
  end
end

if doAll || strcmpi(stage,'dfm')
  cases = { 'reference band',                 struct()
            'fracture without capillarity',   struct('fracPc','zero')
            'matrix 0.5 mD',                  struct('k',0.5)
            'matrix 8 mD',                    struct('k',8)
            'injection 0.1 m3/day',           struct('qinj',0.1)
            'injection 2 m3/day',             struct('qinj',2)
            'matrix twice as thick',          struct('Ly',8)
            'oil 10 cP',                      struct('muO',10)
            'column 30 of 40',                struct('col',30) };
  fprintf('\n=== RESOLVED FRACTURE BAND ===\n');
  fprintf('%-30s %7s %7s | %8s %9s %9s | %7s %9s %9s | %10s %10s\n', 'case', 't_c [d]', 'u(1)', 'R2 multi', 'rms multi', ...
          'rms single', 'kappa', 'rms multi', 'rms single', 'held multi', 'held single');
  D = struct([]);
  for i = 1:size(cases,1)
    o = dfmBand(cases{i,2});
    m = scoreCase(spec, o.tD, o.u, o.rho);
    h = heldOut(o.tD, o.u, o.rho, 1);
    D(i).name = cases{i,1}; D(i).P = o.P; D(i).tD = o.tD; D(i).u = o.u; D(i).rho = o.rho; D(i).m = m; D(i).h = h;
    D(i).tc_days = o.tc_days;
    fprintf('%-30s %7.2f %7.3f | %8.4f %9.2e %9.2e | %7.3f %9.2e %9.2e | %10.2e %10.2e\n', cases{i,1}, o.tc_days, ...
            interp1(o.tD, o.u, 1), m.R2a, m.rmsA, m.rmsSa, m.kappa, m.rmsB, m.rmsSb, h.rmsM, h.rmsS);
    save('-v7','results/res_validation_dfm.mat','D');
  end
  r0 = arrayfun(@(d) d.m.rmsSa/d.m.rmsA, D); r1 = arrayfun(@(d) d.m.rmsSb/d.m.rmsB, D);
  rh = arrayfun(@(d) d.h.rmsS/d.h.rmsM, D);
  fprintf('error of the single rate over that of the multirate form, median and range over %d trajectories:\n', numel(D));
  fprintf('   zero parameters %.1f (%.1f to %.1f); one parameter %.1f (%.1f to %.1f); calibrated on tD < 1 and scored later %.1f (%.1f to %.1f)\n', ...
          median(r0), min(r0), max(r0), median(r1), min(r1), max(r1), median(rh), min(rh), max(rh));
  fprintf('points per trajectory %d: %d to calibrate, %d to score\n', numel(D(1).tD), D(1).h.nFit, D(1).h.nTest);
end
fprintf('\nrun_validation_suite(%s) finished\n', stage);
end

% ---------------------------------------------------------------- helpers
function c = capStep(tD, T)
% steps no longer than a fortieth of the ramp while the level is moving
if tD < 1.2*T, c = T/40; else, c = inf; end
end

function m = scoreCase(spec, tD, u, y)
% the frozen closures, with zero parameters and with one time-scale factor each
sst = sum((y - mean(y)).^2);
kap = logspace(-1.5, 2.5, 801);
% multirate
ya = kernelResponse(spec.alN, spec.b, tD, u);
m.R2a = 1 - sum((ya - y).^2)/sst; m.rmsA = sqrt(mean((ya - y).^2)); m.maxA = max(abs(ya - y));
e = zeros(size(kap));
for i = 1:numel(kap), e(i) = sum((kernelResponse(kap(i)*spec.alN, spec.b, tD, u) - y).^2); end
[~, ib] = min(e); m.kappa = kap(ib);
yb = kernelResponse(m.kappa*spec.alN, spec.b, tD, u);
m.R2b = 1 - sum((yb - y).^2)/sst; m.rmsB = sqrt(mean((yb - y).^2)); m.maxB = max(abs(yb - y));
% single rate
ys = kernelResponse(spec.ab, 1, tD, u);
m.R2Sa = 1 - sum((ys - y).^2)/sst; m.rmsSa = sqrt(mean((ys - y).^2));
for i = 1:numel(kap), e(i) = sum((kernelResponse(kap(i)*spec.ab, 1, tD, u) - y).^2); end
[~, ib] = min(e); m.kappaS = kap(ib);
ysb = kernelResponse(m.kappaS*spec.ab, 1, tD, u);
m.R2Sb = 1 - sum((ysb - y).^2)/sst; m.rmsSb = sqrt(mean((ysb - y).^2));
m.ya = ya; m.yb = yb; m.ys = ys; m.ysb = ysb;
end

function h = heldOut(tD, u, y, tSplit)
% each form calibrated on the points before tSplit and scored on the later ones
iF = find(tD <= tSplit); iP = find(tD > tSplit); n = numel(tD);
al = logspace(-5, 4, 19).';
Phi = zeros(n, numel(al));
for j = 1:numel(al), Phi(:,j) = kernelResponse(al(j), 1, tD, u); end
w = lsqnonneg([Phi(iF,:); 1e2*ones(1,numel(al))], [y(iF); 1e2]);
pm = Phi*w;
as = logspace(-5, 4, 721); best = inf; ps = [];
for a = as
  c = kernelResponse(a, 1, tD, u);
  e = sum((c(iF) - y(iF)).^2);
  if e < best, best = e; ps = c; h.aS = a; end
end
h.nFit = numel(iF); h.nTest = numel(iP); h.tSplit = tSplit;
h.rmsM = sqrt(mean((pm(iP) - y(iP)).^2)); h.rmsS = sqrt(mean((ps(iP) - y(iP)).^2));
h.rmsMfit = sqrt(mean((pm(iF) - y(iF)).^2)); h.rmsSfit = sqrt(mean((ps(iF) - y(iF)).^2));
h.pm = pm; h.ps = ps; h.nActive = nnz(w > 1e-6);
end
