function run_fi_slab(stage)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% THE FULLY IMPLICIT MODEL ON THE SLAB, AGAINST THE SEQUENTIAL SOLVER.
%
% The two solvers do not carry the same physical model. The sequential solver
% is incompressible, has no matrix pressure and controls the producer by a
% cell held at fixed pressure. The fully implicit model is slightly
% compressible, carries a matrix pressure that exchanges with the fracture
% pressure, and has well models. They coincide in the limit of vanishing
% compressibility, small time step and fine grid, which this script checks.
%
%   'dt'      time steps of 30, 15, 7.5 and 3.75 days on the 21 x 21 grid
%   'grid'    grids of 21, 42 and 84 cells a side at 7.5 days
%   'comp'    compressibility times 1, 0.1 and 0.01 at 7.5 days
%   'sigmap'  the pressure-exchange coefficient times 0, 0.1, 1 and 10: the
%             recovery and the largest difference between the fracture and
%             the matrix pressure
%   'closures' Kazemi with the slab shape factor, single rate and multirate at
%             spacings of 1, 3, 8 and 20 m
%   'balance' the water and oil balances against the tolerance of the Newton
%             iteration
%
% Needs MRST and, for the comparison, results/res_seq_convergence.mat.
% Writes results/res_fi_slab_<stage>.mat.

if nargin < 1 || isempty(stage), stage = 'all'; end
pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
r = mrst_root(); run(fullfile(r,'startup.m'));
mrstModule add ad-core ad-props ad-blackoil dual-porosity
doAll = strcmpi(stage,'all');
base = struct('nx',21,'ny',21,'nz',1,'Lx',210,'Ly',210,'Lz',1,'kf',400,'phif',0.02,'L',3, ...
              'Qinj',20,'p0',200,'bhp',190,'Tday',1080,'dtDay',7.5,'gravity',false);
seq = [];
if exist('results/res_seq_convergence.mat','file')
  S = load('results/res_seq_convergence.mat'); seq = S.C(strcmp({S.C.part},'b'));
end
hdr = '%-22s %10s %10s %10s %10s %9s\n';

if doAll || strcmpi(stage,'dt')
  fprintf('=== time step, 21 x 21 ===\n'); fprintf(hdr, 'case', 'single', 'multi', 'gap [pts]', 'balance', 'time [s]');
  A = struct([]);
  for dt = [30 15 7.5 3.75]
    A = [A, pair(setfield(base,'dtDay',dt), sprintf('dt %g d', dt))]; %#ok<AGROW,SFLD>
    save('-v7','results/res_fi_slab_dt.mat','A');
  end
  report(A, seq, 21);
end

if doAll || strcmpi(stage,'grid')
  fprintf('\n=== grid, 7.5 days ===\n'); fprintf(hdr, 'case', 'single', 'multi', 'gap [pts]', 'balance', 'time [s]');
  B = struct([]);
  for n = [21 42 84]
    P = base; P.nx = n; P.ny = n;
    B = [B, pair(P, sprintf('%d x %d', n, n))]; %#ok<AGROW>
    save('-v7','results/res_fi_slab_grid.mat','B');
  end
  if ~isempty(seq)
    for i = 1:numel(B)
      n = B(i).P.nx;
      a = seq([seq.n] == n & strcmp({seq.mode},'singlerate')); b = seq([seq.n] == n & strcmp({seq.mode},'multirate'));
      if ~isempty(a)
        fprintf('%d x %d: fully implicit minus sequential, single %+.4f, multi %+.4f, gap %+.2f points\n', n, n, ...
                B(i).recS - a.rec, B(i).recM - b.rec, B(i).gap - 100*(a.rec - b.rec));
      end
    end
  end
end

if doAll || strcmpi(stage,'comp')
  fprintf('\n=== compressibility, 21 x 21, 7.5 days ===\n'); fprintf(hdr, 'case', 'single', 'multi', 'gap [pts]', 'balance', 'time [s]');
  Cc = struct([]);
  for cf = [1 0.1 0.01]
    P = base; P.cW = 4e-10*cf; P.cO = 1e-9*cf;
    Cc = [Cc, pair(P, sprintf('compressibility x %g', cf))]; %#ok<AGROW>
    save('-v7','results/res_fi_slab_comp.mat','Cc');
  end
  P = base; P.cW = 4e-12; P.cO = 1e-11; P.dtDay = 3.75;
  Cc = [Cc, pair(P, 'x 0.01, dt 3.75 d')];
  save('-v7','results/res_fi_slab_comp.mat','Cc');
  report(Cc, seq, 21);
end

if doAll || strcmpi(stage,'sigmap')
  fprintf('\n=== pressure-exchange coefficient, 21 x 21, 7.5 days ===\n');
  fprintf('%-10s %10s %10s %14s %10s\n', 'factor', 'recovery', 'pAvg end', 'max |pf-pm|', 'Newton');
  Sp = struct([]);
  for fac = [0 0.1 1 10]
    P = base; P.sigmaPfac = fac; P.closure = 'multirate';
    o = sectorFI(P);
    Sp(end+1).fac = fac; Sp(end).rec = o.recovery; Sp(end).pAvg = o.pAvg(end); Sp(end).dpfm = o.dpfm; %#ok<AGROW>
    Sp(end).newton = sum(o.newton); Sp(end).mb = o.mbMax;
    fprintf('%-10g %10.5f %10.2f %11.4f bar %10d\n', fac, o.recovery, o.pAvg(end), o.dpfm, sum(o.newton));
    save('-v7','results/res_fi_slab_sigmap.mat','Sp');
  end
  % the same under strong depletion, where the pressure exchange carries the expansion of the matrix
  fprintf('under depletion, producer at 100 bar:\n');
  for fac = [0 0.1 1 10]
    P = base; P.sigmaPfac = fac; P.closure = 'multirate'; P.bhp = 100;
    o = sectorFI(P);
    Sp(end+1).fac = fac; Sp(end).rec = o.recovery; Sp(end).pAvg = o.pAvg(end); Sp(end).dpfm = o.dpfm; %#ok<AGROW>
    Sp(end).newton = sum(o.newton); Sp(end).mb = o.mbMax; Sp(end).bhp = 100;
    fprintf('%-10g %10.5f %10.2f %11.4f bar %10d\n', fac, o.recovery, o.pAvg(end), o.dpfm, sum(o.newton));
    save('-v7','results/res_fi_slab_sigmap.mat','Sp');
  end
  sp = 12/3^2*1*milli*darcy;
  fprintf('coefficient at L = 3 m: 12 k_m / L^2 = %.3e (dimensionless), shape factor %.3f per m2\n', sp, 12/9);
end
if doAll || strcmpi(stage,'closures')
  fprintf('\n=== three closures, fully implicit, 21 x 21, 7.5 days ===\n');
  fprintf('%5s %10s %10s %10s %12s %12s\n', 'L [m]', 'Kazemi', 'single', 'multi', 'K - M [pts]', 'S - M [pts]');
  Cl = struct([]);
  for L = [1 3 8 20]
    P = base; P.L = L;
    k = sectorFI(setfield(setfield(P,'closure','kazemi'),'shape','slab')); %#ok<SFLD>
    a = sectorFI(setfield(P,'closure','singlerate')); %#ok<SFLD>
    b = sectorFI(setfield(P,'closure','multirate'));  %#ok<SFLD>
    Cl(end+1).L = L; Cl(end).recK = k.recovery; Cl(end).recS = a.recovery; Cl(end).recM = b.recovery; %#ok<AGROW>
    Cl(end).t = b.t; Cl(end).wcK = k.wcut; Cl(end).wcS = a.wcut; Cl(end).wcM = b.wcut;
    Cl(end).recTK = k.rec; Cl(end).recTS = a.rec; Cl(end).recTM = b.rec; Cl(end).btK = k.bt_days; Cl(end).btS = a.bt_days; Cl(end).btM = b.bt_days;
    fprintf('%5g %10.4f %10.4f %10.4f %12.2f %12.2f\n', L, k.recovery, a.recovery, b.recovery, 100*(k.recovery-b.recovery), 100*(a.recovery-b.recovery));
    save('-v7','results/res_fi_slab_closures.mat','Cl');
  end
end

if doAll || strcmpi(stage,'balance')
  fprintf('\n=== phase balances against the tolerance of the Newton iteration, multirate, 21 x 21, 7.5 days ===\n');
  fprintf('%-28s %12s %12s %10s %8s\n', 'tolerance', 'water', 'oil', 'recovery', 'Newton');
  Bl = struct([]);
  tols = {[], [], 'module default (CNV 1e-3)'; 1e-5, 1e-9, 'CNV 1e-5, MB 1e-9'; 1e-7, 1e-11, 'CNV 1e-7, MB 1e-11'};
  for i = 1:size(tols,1)
    P = base; P.closure = 'multirate'; P.tolCNV = tols{i,1}; P.tolMB = tols{i,2};
    o = sectorFI(P);
    Bl(end+1).name = tols{i,3}; Bl(end).mbW = o.mbMax; Bl(end).mbO = o.mbOilMax; Bl(end).rec = o.recovery; Bl(end).newton = sum(o.newton); %#ok<AGROW>
    fprintf('%-28s %12.2e %12.2e %10.6f %8d\n', tols{i,3}, o.mbMax, o.mbOilMax, o.recovery, sum(o.newton));
    save('-v7','results/res_fi_slab_balance.mat','Bl');
  end
end
fprintf('\nrun_fi_slab(%s) finished\n', stage);
end

function R = pair(P, name)
a = sectorFI(setfield(P,'closure','singlerate')); %#ok<SFLD>
b = sectorFI(setfield(P,'closure','multirate'));  %#ok<SFLD>
R = struct('name',name,'P',P,'recS',a.recovery,'recM',b.recovery,'gap',100*(a.recovery-b.recovery), ...
           'mb',max(a.mbMax,b.mbMax),'time',a.time+b.time,'btS',a.bt_days,'btM',b.bt_days, ...
           't',b.t,'recTm',b.rec,'recTs',a.rec,'wcM',b.wcut,'wcS',a.wcut,'memGap',b.memGap);
fprintf('%-22s %10.5f %10.5f %10.3f %10.1e %9.0f\n', name, a.recovery, b.recovery, R.gap, R.mb, R.time);
end

function report(A, seq, n)
if isempty(seq), return; end
a = seq([seq.n] == n & strcmp({seq.mode},'singlerate')); b = seq([seq.n] == n & strcmp({seq.mode},'multirate'));
if isempty(a), return; end
fprintf('sequential on the same grid: single %.5f, multi %.5f, gap %.3f\n', a.rec, b.rec, 100*(a.rec-b.rec));
for i = 1:numel(A)
  fprintf('   %-22s minus sequential: single %+.4f, multi %+.4f, gap %+.3f points\n', A(i).name, ...
          A(i).recS - a.rec, A(i).recM - b.rec, A(i).gap - 100*(a.rec-b.rec));
end
end
