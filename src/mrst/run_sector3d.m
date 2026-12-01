function run_sector3d(stage)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% THE THREE CLOSURES ON THE SAME THREE-DIMENSIONAL SECTOR.
%
%   'closures'  Kazemi, single-rate and multirate transfer at spacings of 3, 8
%               and 20 m on the homogeneous sector of 300 x 300 x 30 m, fully
%               implicit, 2200 days. The spread of each closure with the
%               assumed spacing, and the gap between closures at each spacing.
%   'refine'    the multirate and single-rate runs at 3 m on grids of
%               10x10x2, 20x20x4 and 30x30x6 cells and at half the time step.
%   'hetero'    heterogeneous sectors: the fracture permeability is a
%               correlated lognormal field and the spacing another, both
%               closures see the same fields, and the gap between them is
%               compared with the gap on the homogeneous sector at the median
%               spacing. Eight realizations at a moderate contrast and four at
%               a strong one.
%   'kazemi'    the Kazemi closure with the shape factor of a slab on the
%               homogeneous sector and on the same heterogeneous fields. The
%               stage 'closures' runs it with the shape factor of a cube.
%
% Needs MRST. Each stage writes its own file in results/.

if nargin < 1 || isempty(stage), stage = 'all'; end
pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
r = mrst_root(); run(fullfile(r,'startup.m'));
mrstModule add ad-core ad-props ad-blackoil dual-porosity
doAll = strcmpi(stage,'all');

if doAll || strcmpi(stage,'closures')
  cl = {'kazemi','singlerate','multirate'}; Ls = [3 8 20];
  fprintf('=== three closures, three spacings ===\n');
  fprintf('%-11s %5s %10s %10s %10s %12s\n', 'closure', 'L [m]', 'recovery', 'bt [d]', 'wcut end', 'balance');
  R = struct([]); q = 0;
  for ic = 1:3
    for il = 1:3
      o = sectorFI(struct('closure', cl{ic}, 'L', Ls(il)));
      q = q + 1; R(q).closure = cl{ic}; R(q).L = Ls(il); R(q).rec = o.recovery; %#ok<*AGROW>
      R(q).bt = o.bt_days; R(q).t = o.t; R(q).qO = o.qO; R(q).wcut = o.wcut; R(q).recT = o.rec;
      R(q).mb = o.mbMax; R(q).pAvg = o.pAvg; R(q).time = o.time;
      fprintf('%-11s %5g %10.4f %10.0f %10.3f %12.1e\n', cl{ic}, Ls(il), o.recovery, o.bt_days, o.wcut(end), o.mbMax);
    end
    save('-v7','results/res_sector3d_closures.mat','R');
  end
  rec = reshape([R.rec], 3, 3);                     % rows spacing, columns closure
  fprintf('\nspread over the spacing: Kazemi %.3f, single-rate %.3f, multirate %.3f\n', ...
          max(rec(:,1))-min(rec(:,1)), max(rec(:,2))-min(rec(:,2)), max(rec(:,3))-min(rec(:,3)));
  fprintf('single-rate minus multirate at 3, 8, 20 m: %+.2f %+.2f %+.2f points\n', 100*(rec(:,2)-rec(:,3)));
  fprintf('Kazemi minus multirate at 3, 8, 20 m: %+.2f %+.2f %+.2f points\n', 100*(rec(:,1)-rec(:,3)));
end

if doAll || strcmpi(stage,'refine')
  fprintf('\n=== grid and time-step refinement, 3 m ===\n');
  fprintf('%-11s %10s %6s %10s %8s %10s\n', 'closure', 'grid', 'dt [d]', 'recovery', 'bt [d]', 'time [s]');
  cases = {[10 10 2 25], [20 20 4 25], [20 20 4 12.5], [30 30 6 25]};
  F = struct([]); q = 0;
  for ig = 1:numel(cases)
    c = cases{ig};
    for cl = {'singlerate','multirate'}
      o = sectorFI(struct('closure', cl{1}, 'L', 3, 'nx', c(1), 'ny', c(2), 'nz', c(3), 'dtDay', c(4)));
      q = q + 1; F(q).closure = cl{1}; F(q).grid = c(1:3); F(q).dt = c(4); F(q).rec = o.recovery;
      F(q).bt = o.bt_days; F(q).time = o.time; F(q).t = o.t; F(q).recT = o.rec; F(q).wcut = o.wcut;
      fprintf('%-11s %10s %6g %10.4f %8.0f %10.0f\n', cl{1}, sprintf('%dx%dx%d', c(1:3)), c(4), o.recovery, o.bt_days, o.time);
    end
    save('-v7','results/res_sector3d_refine.mat','F');
  end
  rec = reshape([F.rec], 2, []);
  fprintf('gap single-rate minus multirate on the four settings: %s points\n', mat2str(round(100*(rec(1,:)-rec(2,:)),2)));
end

if doAll || strcmpi(stage,'hetero')
  fprintf('\n=== heterogeneous sectors ===\n');
  Lmed = 8;
  base = struct('L', Lmed);
  oS = sectorFI(setfield(base, 'closure', 'singlerate')); %#ok<SFLD>
  oM = sectorFI(setfield(base, 'closure', 'multirate'));  %#ok<SFLD>
  gap0 = 100*(oS.recovery - oM.recovery);
  fprintf('homogeneous, L = %g m: single-rate %.4f, multirate %.4f, gap %+.2f points\n', Lmed, oS.recovery, oM.recovery, gap0);
  H = struct([]); q = 0;
  levels = {[1.0 0.5 8], [2.0 0.8 4]};              % sd of ln kf, sd of ln L, realizations
  fprintf('%8s %8s %5s %10s %10s %10s %14s\n', 'sd ln k', 'sd ln L', 'seed', 'single', 'multi', 'gap [pts]', 'L range [m]');
  for iv = 1:numel(levels)
    sk = levels{iv}(1); sl = levels{iv}(2);
    for seed = 1:levels{iv}(3)
      [kfM, Lf] = sectorFields(20, 20, 4, sk, sl, Lmed, seed);
      a = sectorFI(struct('closure','singlerate','L',Lf,'kfMult',kfM));
      b = sectorFI(struct('closure','multirate','L',Lf,'kfMult',kfM));
      q = q + 1; H(q).sk = sk; H(q).sl = sl; H(q).seed = seed; H(q).recS = a.recovery; H(q).recM = b.recovery;
      H(q).gap = 100*(a.recovery - b.recovery); H(q).Lrange = [min(Lf) max(Lf)]; H(q).kRange = [min(kfM) max(kfM)];
      H(q).btS = a.bt_days; H(q).btM = b.bt_days;
      fprintf('%8.1f %8.1f %5d %10.4f %10.4f %10.2f %7.1f to %4.1f\n', sk, sl, seed, a.recovery, b.recovery, H(q).gap, min(Lf), max(Lf));
      save('-v7','results/res_sector3d_hetero.mat','H','gap0','oS','oM','Lmed');
    end
    g = [H([H.sk] == sk).gap];
    fprintf('   gap over %d realizations: mean %+.2f, sd %.2f, range %+.2f to %+.2f; homogeneous %+.2f\n', ...
            numel(g), mean(g), std(g), min(g), max(g), gap0);
  end
end
if doAll || strcmpi(stage,'kazemi')
  % The Kazemi closure with the shape factor of a slab, 4 k_m/L^2, which is the
  % geometry the kernel was calibrated on: homogeneous sector at the three
  % spacings, and the heterogeneous fields of the stage above.
  fprintf('\n=== Kazemi closure, slab shape factor ===\n');
  Ls = [3 8 20]; KZ = struct([]);
  fprintf('%5s %10s %10s %10s %12s\n', 'L [m]', 'recovery', 'bt [d]', 'wcut end', 'balance');
  for il = 1:3
    o = sectorFI(struct('closure','kazemi','shape','slab','L',Ls(il)));
    KZ(il).L = Ls(il); KZ(il).rec = o.recovery; KZ(il).bt = o.bt_days; KZ(il).t = o.t; KZ(il).recT = o.rec; %#ok<*AGROW>
    KZ(il).wcut = o.wcut; KZ(il).mb = o.mbMax; KZ(il).qO = o.qO;
    fprintf('%5g %10.4f %10.0f %10.3f %12.1e\n', Ls(il), o.recovery, o.bt_days, o.wcut(end), o.mbMax);
    save('-v7','results/res_sector3d_kazemi.mat','KZ');
  end
  Lmed = 8; HK = struct([]); q = 0;
  levels = {[1.0 0.5 8], [2.0 0.8 4]};
  fprintf('%8s %8s %5s %10s\n', 'sd ln k', 'sd ln L', 'seed', 'Kazemi');
  for iv = 1:numel(levels)
    sk = levels{iv}(1); sl = levels{iv}(2);
    for seed = 1:levels{iv}(3)
      [kfM, Lf] = sectorFields(20, 20, 4, sk, sl, Lmed, seed);
      a = sectorFI(struct('closure','kazemi','shape','slab','L',Lf,'kfMult',kfM));
      q = q + 1; HK(q).sk = sk; HK(q).sl = sl; HK(q).seed = seed; HK(q).recK = a.recovery; HK(q).btK = a.bt_days;
      fprintf('%8.1f %8.1f %5d %10.4f\n', sk, sl, seed, a.recovery);
      save('-v7','results/res_sector3d_kazemi.mat','KZ','HK');
    end
  end
  if exist('results/res_sector3d_closures.mat','file') && exist('results/res_sector3d_hetero.mat','file')
    C = load('results/res_sector3d_closures.mat'); H = load('results/res_sector3d_hetero.mat');
    mu = C.R(strcmp({C.R.closure},'multirate')); sr = C.R(strcmp({C.R.closure},'singlerate')); kc = C.R(strcmp({C.R.closure},'kazemi'));
    fprintf('homogeneous, recovery at 3, 8, 20 m: Kazemi slab %s, Kazemi cube %s, single %s, multirate %s\n', ...
            mat2str(round([KZ.rec],4)), mat2str(round([kc.rec],4)), mat2str(round([sr.rec],4)), mat2str(round([mu.rec],4)));
    fprintf('Kazemi slab minus multirate: %s points; single minus multirate: %s points\n', ...
            mat2str(round(100*([KZ.rec]-[mu.rec]),2)), mat2str(round(100*([sr.rec]-[mu.rec]),2)));
    g = 100*([HK.recK] - [H.H.recM]);
    for sk = [1 2]
      i = [HK.sk] == sk;
      fprintf('heterogeneous, sd ln k %.0f: Kazemi slab minus multirate, mean %+.2f, sd %.2f, range %+.2f to %+.2f points over %d realizations\n', ...
              sk, mean(g(i)), std(g(i)), min(g(i)), max(g(i)), nnz(i));
    end
  end
end
fprintf('\nrun_sector3d(%s) finished\n', stage);
end
