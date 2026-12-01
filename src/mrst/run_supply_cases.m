function run_supply_cases(stage)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% THE SECTORS WITH THE KERNEL DRIVEN BY THE SUPPLY FORCING.
%
% In the convolution form the matrix follows the fracture saturation, which is
% the picture of a segregated fracture. In the supply form the matrix goes to
% capillary equilibrium wherever the fracture holds water, which is the
% picture of a dispersed fracture flow with no capillary pressure, and the one
% the Kazemi closure shares. This script repeats the sector runs in the supply
% form, so that the multirate and single-rate closures can be compared with
% the Kazemi closure on equal terms.
%
%   'slab'    sequential solver, slab sector, spacings of 1, 3, 8 and 20 m,
%             multirate and single rate, and the fade-out saturation varied
%   'fislab'  the same in the fully implicit model
%   'sector'  three-dimensional sector at 3, 8 and 20 m, and the
%             heterogeneous fields of run_sector3d
%   'stress'  the slab at a prescribed uniform effective stress of 0 to 30 MPa
%
% Needs MRST. Writes results/res_supply_<stage>.mat.

if nargin < 1 || isempty(stage), stage = 'all'; end
pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
r = mrst_root(); run(fullfile(r,'startup.m'));
mrstModule add ad-core ad-props ad-blackoil incomp dual-porosity
doAll = strcmpi(stage,'all');

if doAll || strcmpi(stage,'slab')
  fprintf('=== slab sector, sequential solver, supply forcing ===\n');
  fprintf('%5s %10s %10s %12s %10s %10s %12s\n', 'L [m]', 'single', 'multi', 'S - M [pts]', 'bt S [d]', 'bt M [d]', 'balance');
  Ls = [1 3 8 20]; A = struct([]);
  for i = 1:numel(Ls)
    a = mincFieldEval(struct('mode','singlerate','forcing','supply','L',Ls(i),'nout',600,'PVI',3.5));
    b = mincFieldEval(struct('mode','multirate','forcing','supply','L',Ls(i),'nout',600,'PVI',3.5));
    A(i).L = Ls(i); A(i).recS = a.recovery; A(i).recM = b.recovery; A(i).btS = a.bt_days; A(i).btM = b.bt_days; %#ok<*AGROW>
    A(i).mb = max(abs([a.mbWaterRel b.mbWaterRel])); A(i).t = b.t/86400; A(i).wcM = b.wc; A(i).wcS = a.wc; A(i).recTM = b.rec; A(i).recTS = a.rec;
    fprintf('%5g %10.4f %10.4f %12.2f %10.1f %10.1f %12.1e\n', Ls(i), a.recovery, b.recovery, 100*(a.recovery-b.recovery), a.bt_days, b.bt_days, A(i).mb);
    save('-v7','results/res_supply_slab.mat','A');
  end
  fprintf('fade-out saturation, multirate, L = 3 m: ');
  S0 = struct([]);
  for s0 = [0.02 0.05 0.1 0.2 0.4]
    o = mincFieldEval(struct('mode','multirate','forcing','supply','s0',s0,'L',3,'nout',600,'PVI',3.5));
    S0(end+1).s0 = s0; S0(end).rec = o.recovery;
    fprintf('s0 %.2f: %.4f   ', s0, o.recovery);
  end
  fprintf('\n');
  % Courant number and grid, multirate, L = 3 m
  o1 = mincFieldEval(struct('mode','multirate','forcing','supply','L',3,'nout',600,'PVI',3.5,'cfl',0.45));
  o2 = mincFieldEval(struct('mode','multirate','forcing','supply','L',3,'nout',600,'PVI',3.5,'nx',42,'ny',42));
  fprintf('multirate, L = 3 m: Courant number halved %.5f, grid 42 x 42 %.5f, against %.5f\n', o1.recovery, o2.recovery, A(2).recM);
  chk = struct('cflHalf', o1.recovery, 'grid42', o2.recovery);
  save('-v7','results/res_supply_slab.mat','A','S0','chk');
end

if doAll || strcmpi(stage,'fislab')
  fprintf('\n=== slab sector, fully implicit, supply forcing ===\n');
  fprintf('%5s %10s %10s %12s\n', 'L [m]', 'single', 'multi', 'S - M [pts]');
  base = struct('nx',21,'ny',21,'nz',1,'Lx',210,'Ly',210,'Lz',1,'kf',400,'phif',0.02,'L',3, ...
                'Qinj',20,'p0',200,'bhp',190,'Tday',1080,'dtDay',7.5,'gravity',false,'forcing','supply');
  B = struct([]);
  for L = [1 3 8 20]
    P = base; P.L = L;
    a = sectorFI(setfield(P,'closure','singlerate')); %#ok<SFLD>
    b = sectorFI(setfield(P,'closure','multirate'));  %#ok<SFLD>
    B(end+1).L = L; B(end).recS = a.recovery; B(end).recM = b.recovery; B(end).t = b.t; B(end).wcS = a.wcut; B(end).wcM = b.wcut;
    B(end).recTS = a.rec; B(end).recTM = b.rec; B(end).mb = max(a.mbMax, b.mbMax);
    fprintf('%5g %10.4f %10.4f %12.2f\n', L, a.recovery, b.recovery, 100*(a.recovery-b.recovery));
    save('-v7','results/res_supply_fislab.mat','B');
  end
  if exist('results/res_fi_slab_closures.mat','file')
    C = load('results/res_fi_slab_closures.mat'); Cl = C.Cl;
    fprintf('Kazemi, slab shape factor, on the same runs: %s\n', mat2str(round([Cl.recK],4)));
    fprintf('Kazemi minus multirate (supply): %s points; minus single rate (supply): %s points\n', ...
            mat2str(round(100*([Cl.recK]-[B.recM]),2)), mat2str(round(100*([Cl.recK]-[B.recS]),2)));
    fprintf('multirate, supply minus target forcing: %s points\n', mat2str(round(100*([B.recM]-[Cl.recM]),2)));
  end
end

if doAll || strcmpi(stage,'sector')
  fprintf('\n=== three-dimensional sector, supply forcing ===\n');
  fprintf('%5s %10s %10s %12s %8s %8s\n', 'L [m]', 'single', 'multi', 'S - M [pts]', 'bt S', 'bt M');
  Ls = [3 8 20]; Sc = struct([]);
  for i = 1:3
    a = sectorFI(struct('closure','singlerate','forcing','supply','L',Ls(i)));
    b = sectorFI(struct('closure','multirate','forcing','supply','L',Ls(i)));
    Sc(i).L = Ls(i); Sc(i).recS = a.recovery; Sc(i).recM = b.recovery; Sc(i).btS = a.bt_days; Sc(i).btM = b.bt_days;
    Sc(i).t = b.t; Sc(i).recTS = a.rec; Sc(i).recTM = b.rec; Sc(i).wcS = a.wcut; Sc(i).wcM = b.wcut;
    fprintf('%5g %10.4f %10.4f %12.2f %8.0f %8.0f\n', Ls(i), a.recovery, b.recovery, 100*(a.recovery-b.recovery), a.bt_days, b.bt_days);
    save('-v7','results/res_supply_sector.mat','Sc');
  end
  % the heterogeneous fields of run_sector3d, multirate and single rate
  Lmed = 8; Hs = struct([]); q = 0;
  levels = {[1.0 0.5 8], [2.0 0.8 4]};
  fprintf('%8s %8s %5s %10s %10s\n', 'sd ln k', 'sd ln L', 'seed', 'single', 'multi');
  for iv = 1:numel(levels)
    sk = levels{iv}(1); sl = levels{iv}(2);
    for seed = 1:levels{iv}(3)
      [kfM, Lf] = sectorFields(20, 20, 4, sk, sl, Lmed, seed);
      a = sectorFI(struct('closure','singlerate','forcing','supply','L',Lf,'kfMult',kfM));
      b = sectorFI(struct('closure','multirate','forcing','supply','L',Lf,'kfMult',kfM));
      q = q + 1; Hs(q).sk = sk; Hs(q).sl = sl; Hs(q).seed = seed; Hs(q).recS = a.recovery; Hs(q).recM = b.recovery;
      fprintf('%8.1f %8.1f %5d %10.4f %10.4f\n', sk, sl, seed, a.recovery, b.recovery);
      save('-v7','results/res_supply_sector.mat','Sc','Hs');
    end
  end
  if exist('results/res_sector3d_kazemi.mat','file')
    K = load('results/res_sector3d_kazemi.mat');
    fprintf('homogeneous: Kazemi slab %s; Kazemi minus multirate (supply) %s points; single minus multirate (supply) %s points\n', ...
            mat2str(round([K.KZ.rec],4)), mat2str(round(100*([K.KZ.rec]-[Sc.recM]),2)), mat2str(round(100*([Sc.recS]-[Sc.recM]),2)));
    if isfield(K,'HK') && numel(K.HK) == numel(Hs)
      g = 100*([K.HK.recK] - [Hs.recM]); g2 = 100*([Hs.recS] - [Hs.recM]);
      for sk = [1 2]
        i = [Hs.sk] == sk;
        fprintf('heterogeneous, sd ln k %.0f, %d realizations: Kazemi minus multirate %+.2f (sd %.2f); single minus multirate %+.2f (sd %.2f) points\n', ...
                sk, nnz(i), mean(g(i)), std(g(i)), mean(g2(i)), std(g2(i)));
      end
    end
  end
end
if doAll || strcmpi(stage,'stress')
  fprintf('\n=== slab sector, prescribed uniform effective stress, L = 3 m, supply forcing ===\n');
  fprintf('%8s %10s %10s %10s\n', 'stress', 'both', 'porosity', 'rates');
  sig = [0 7.5 15 22.5 30]; St = struct([]);
  for i = 1:numel(sig)
    a = mincFieldEval(struct('forcing','supply','sigEff',sig(i),'PVI',3.5));
    b = mincFieldEval(struct('forcing','supply','sigEff',sig(i),'gc',0,'PVI',3.5));
    c = mincFieldEval(struct('forcing','supply','sigEff',0,'kappa',exp(-0.03*sig(i)),'PVI',3.5));
    St(i).sig = sig(i); St(i).both = a.recovery; St(i).poro = b.recovery; St(i).rates = c.recovery;
    fprintf('%8.1f %10.4f %10.4f %10.4f\n', sig(i), a.recovery, b.recovery, c.recovery);
  end
  fprintf('0 to 30 MPa: both %+.2f, porosity alone %+.2f, rates alone %+.2f points\n', ...
          100*(St(end).both-St(1).both), 100*(St(end).poro-St(1).poro), 100*(St(end).rates-St(1).rates));
  save('-v7','results/res_supply_stress.mat','St');
end
fprintf('\nrun_supply_cases(%s) finished\n', stage);
end
