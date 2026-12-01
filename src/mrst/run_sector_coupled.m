function run_sector_coupled(stage)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% THE COUPLED DEPLETION CASE ON THE SECTOR.
%
% The sector starts at 400 bar and is produced against 150 bar while water is
% injected at 120 m3/day, so the pressure falls and the effective stress on the
% fractures rises unevenly, most near the producer. Flow is the fully implicit
% two-phase dual-porosity model with the multirate closure; the mechanics is
% linear elasticity by the virtual element method, with rollers on the sides
% and the base and a free top, so the total vertical stress stays constant.
%
%   'verify'   the fixed-stress split against the monolithic solve of the same
%              discrete system, on a 10x10x2 grid, whole schedule
%   'main'     20x20x4 grid: all stress effects on; stress-blind properties;
%              fracture permeability only; fracture pore volume only; transfer
%              rates only; properties updated inside the iteration instead of
%              once per step; and the uncoupled run at the uniform stress the
%              first revision would have prescribed
%   'tol'      sensitivity of the split to its tolerance
%   'supply'   the main runs with the kernel in the supply form (not part of 'all')
%
% Needs MRST. Writes results/res_sector_coupled_*.mat.

if nargin < 1 || isempty(stage), stage = 'all'; end
pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
r = mrst_root(); run(fullfile(r,'startup.m'));
mrstModule add ad-core ad-props ad-blackoil dual-porosity vemmech ad-mechanics
doAll = strcmpi(stage,'all');
base = struct('p0',400,'bhp',150,'L',3,'closure','multirate');

if doAll || strcmpi(stage,'verify')
  fprintf('=== fixed-stress split against the monolithic solve, 10x10x2 ===\n');
  B = base; B.nx = 10; B.ny = 10; B.nz = 2;
  B.mech = struct('mode','coupled','tol',1e-8); a = sectorFI(B);
  B.mech = struct('mode','monolithic');         b = sectorFI(B);
  V.split = strip(a); V.mono = strip(b);
  V.dRec = a.recovery - b.recovery; V.dP = max(abs(a.pm - b.pm)); V.dSf = max(abs(a.swf - b.swf));
  V.dSm = max(abs(a.swm - b.swm)); V.dSig = max(abs(a.sigN - b.sigN));
  V.dRecT = max(abs(a.rec - b.rec)); V.dPavg = max(abs(a.pAvg - b.pAvg));
  fprintf('recovery %.6f against %.6f; largest differences: recovery curve %.2e, pressure %.2e bar, Swf %.2e, Swm %.2e, stress %.2e MPa\n', ...
          a.recovery, b.recovery, V.dRecT, V.dP, V.dSf, V.dSm, V.dSig);
  fprintf('iterations per step: min %d, median %g, max %d; contraction: median %.3f, max %.3f\n', ...
          min(a.fsIts), median(a.fsIts), max(a.fsIts), median(a.fsRate,'omitnan'), max(a.fsRate));
  fprintf('Newton iterations: split %d, monolithic %d; time %.0f s against %.0f s\n', sum(a.newton), sum(b.newton), a.time, b.time);
  save('-v7','results/res_sector_coupled_verify.mat','V');
end

if doAll || strcmpi(stage,'main')
  fprintf('\n=== coupled depletion, 20x20x4 ===\n');
  runs = { 'all stress effects',            struct('mode','coupled')
           'stress-blind properties',       struct('mode','coupled','use',[false false false])
           'fracture permeability only',    struct('mode','coupled','use',[true false false])
           'fracture pore volume only',     struct('mode','coupled','use',[false true false])
           'transfer rates only',           struct('mode','coupled','use',[false false true])
           'updated inside the iteration',  struct('mode','coupled','propsLag',false) };
  fprintf('%-30s %10s %8s %10s %12s %10s %8s\n', 'run', 'recovery', 'bt [d]', 'pAvg end', 'stress end', 'FS its', 'rate');
  C = struct([]);
  for i = 1:size(runs,1)
    B = base; B.mech = runs{i,2};
    o = sectorFI(B);
    C(i).name = runs{i,1}; C(i).o = strip(o); C(i).rec = o.recovery; %#ok<*AGROW>
    fprintf('%-30s %10.4f %8.0f %10.1f %5.1f-%5.1f %6.1f/%2d %8.3f\n', runs{i,1}, o.recovery, o.bt_days, ...
            o.pAvg(end), min(o.sigN), max(o.sigN), mean(o.fsIts), max(o.fsIts), median(o.fsRate,'omitnan'));
    save('-v7','results/res_sector_coupled_main.mat','C');
  end
  % the single-rate closure in the same coupled case
  B = base; B.closure = 'singlerate'; B.mech = struct('mode','coupled');
  oS = sectorFI(B);
  fprintf('%-30s %10.4f %8.0f %10.1f %5.1f-%5.1f %6.1f/%2d\n', 'single-rate, all effects', oS.recovery, oS.bt_days, ...
          oS.pAvg(end), min(oS.sigN), max(oS.sigN), mean(oS.fsIts), max(oS.fsIts));
  % what a prescribed uniform stress would have given: the same sector, no
  % mechanics, properties set at the time-averaged mean stress of the coupled run
  o1 = C(1).o; sigMean = sum(o1.sigStat(:,1).*diff([0; o1.t]))/o1.t(end);
  M = struct('sig0',10,'b0',200,'Kni',0.08,'vmRatio',0.75,'gc',0.03);
  apr = @(s) 1 - s./(M.Kni*M.b0 + s/M.vmRatio);
  rr = apr(sigMean)/apr(M.sig0);
  B = base; B.kf = 500*rr^3; B.phif = 0.01*rr; B.kappa = exp(-M.gc*(sigMean - M.sig0));
  oP = sectorFI(B);
  fprintf('%-30s %10.4f %8.0f %10.1f   (uniform %.2f MPa, no mechanics)\n', 'prescribed uniform stress', oP.recovery, oP.bt_days, oP.pAvg(end), sigMean);
  oN = sectorFI(base);
  fprintf('%-30s %10.4f %8.0f %10.1f   (no mechanics, initial properties)\n', 'no mechanics', oN.recovery, oN.bt_days, oN.pAvg(end));
  X.single = strip(oS); X.prescribed = strip(oP); X.none = strip(oN); X.sigMean = sigMean;
  rec = [C.rec];
  fprintf('\nstress effects on the recovery, against stress-blind properties: all %+.2f, permeability %+.2f, pore volume %+.2f, rates %+.2f points; sum of the three %+.2f\n', ...
          100*(rec(1)-rec(2)), 100*(rec(3)-rec(2)), 100*(rec(4)-rec(2)), 100*(rec(5)-rec(2)), 100*(rec(3)+rec(4)+rec(5)-3*rec(2)));
  fprintf('lagged against iterated properties: %+.2e\n', rec(1) - rec(6));
  fprintf('coupled against prescribed uniform stress: %+.2f points; against no mechanics %+.2f points\n', ...
          100*(rec(1)-oP.recovery), 100*(rec(1)-oN.recovery));
  fprintf('single-rate minus multirate in the coupled case: %+.2f points\n', 100*(oS.recovery - rec(1)));
  save('-v7','results/res_sector_coupled_main.mat','C','X');
end

if doAll || strcmpi(stage,'tol')
  fprintf('\n=== tolerance of the split, 10x10x2 ===\n');
  T = struct([]);
  for tol = [1e-3 1e-4 1e-6 1e-8]
    B = base; B.nx = 10; B.ny = 10; B.nz = 2; B.mech = struct('mode','coupled','tol',tol);
    o = sectorFI(B);
    T(end+1).tol = tol; T(end).rec = o.recovery; T(end).its = mean(o.fsIts); T(end).time = o.time;
    fprintf('tol %.0e: recovery %.7f, %.1f iterations per step, %.0f s\n', tol, o.recovery, mean(o.fsIts), o.time);
  end
  save('-v7','results/res_sector_coupled_tol.mat','T');
end
if strcmpi(stage,'supply')
  % the coupled case with the kernel in the supply form, and what it reports
  % about the pressures of the two continua
  fprintf('\n=== coupled depletion, supply form, 20x20x4 ===\n');
  runs = { 'all stress effects',            struct('mode','coupled'),                          'multirate'
           'stress-blind properties',       struct('mode','coupled','use',[false false false]), 'multirate'
           'fracture permeability only',    struct('mode','coupled','use',[true false false]),  'multirate'
           'fracture pore volume only',     struct('mode','coupled','use',[false true false]),  'multirate'
           'transfer rates only',           struct('mode','coupled','use',[false false true]),  'multirate'
           'single rate, all effects',      struct('mode','coupled'),                          'singlerate' };
  fprintf('%-30s %10s %8s %10s %12s %10s\n', 'run', 'recovery', 'bt [d]', 'pAvg end', 'stress end', 'FS its');
  Cs = struct([]);
  for i = 1:size(runs,1)
    B = base; B.forcing = 'supply'; B.closure = runs{i,3}; B.mech = runs{i,2};
    o = sectorFI(B);
    Cs(i).name = runs{i,1}; Cs(i).o = strip(o); Cs(i).rec = o.recovery; Cs(i).dpfm = o.dpfm; %#ok<*AGROW>
    fprintf('%-30s %10.4f %8.0f %10.1f %5.1f-%5.1f %6.1f/%2d\n', runs{i,1}, o.recovery, o.bt_days, o.pAvg(end), ...
            min(o.sigN), max(o.sigN), mean(o.fsIts), max(o.fsIts));
    save('-v7','results/res_sector_coupled_supply.mat','Cs');
  end
  rec = [Cs.rec];
  fprintf('stress effects against stress-blind properties: all %+.2f, permeability %+.2f, pore volume %+.2f, rates %+.2f points\n', ...
          100*(rec(1)-rec(2)), 100*(rec(3)-rec(2)), 100*(rec(4)-rec(2)), 100*(rec(5)-rec(2)));
  fprintf('single rate minus multirate, coupled, supply form: %+.2f points\n', 100*(rec(6)-rec(1)));
  % the target-form main case once more, for the largest difference between the two pressures and the oil balance
  B = base; B.mech = struct('mode','coupled'); o = sectorFI(B);
  fprintf('target form, all effects: recovery %.4f, largest |p_f - p_m| %.3f bar, water balance %.1e, oil balance %.1e\n', ...
          o.recovery, o.dpfm, o.mbMax, o.mbOilMax);
  fprintf('supply form, all effects: largest |p_f - p_m| %.3f bar\n', Cs(1).dpfm);
  extra = struct('dpfmTarget', o.dpfm, 'mbW', o.mbMax, 'mbO', o.mbOilMax, 'recTarget', o.recovery);
  save('-v7','results/res_sector_coupled_supply.mat','Cs','extra');
end
fprintf('\nrun_sector_coupled(%s) finished\n', stage);
end

function s = strip(o)
% keep what the figures and the tables need
keep = {'t','qO','qW','wcut','rec','recovery','bt_days','pAvg','newton','mbMax','fsIts','fsRate', ...
        'fsErr','sigStat','sigN','aperRatio','pm','swf','swm','time','OOIP','PV0','memGap','nc'};
s = struct();
for i = 1:numel(keep)
  if isfield(o, keep{i}), s.(keep{i}) = o.(keep{i}); end
end
end
