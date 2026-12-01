function run_slab_cases(stage)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% THE SLAB SECTOR: deployment case, prescribed-stress cases and cost.
%
%   'deploy'  the three closures at spacings of 1, 3, 8 and 20 m on the slab
%             of 210 x 210 x 1 m, 3.5 pore volumes injected in three years:
%             recovery, breakthrough, the times at which the water cut passes
%             0.5 and 0.8, and the water balance
%   'stress'  the recovery at a prescribed uniform effective stress of 0 to
%             30 MPa: with the closed fracture porosity and the slowed rates
%             together, with each alone, and with the pore volumes injected
%             counted on the pore volume at the given stress or on the pore
%             volume at zero stress
%   'timing'  the cost of the transfer: fracture flow alone, single rate,
%             multirate, nested shells with 7 and 15 shells, eleven repeats of
%             each in rotating order, wall-clock and processor time
%
% Needs MRST. Writes results/res_slab_<stage>.mat.

if nargin < 1 || isempty(stage), stage = 'all'; end
pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
r = mrst_root(); run(fullfile(r,'startup.m'));
mrstModule add ad-core ad-props ad-blackoil incomp
doAll = strcmpi(stage,'all');
PVI = 3.5;

if doAll || strcmpi(stage,'deploy')
  modes = {'singlerate','shells','multirate'}; Ls = [1 3 8 20];
  fprintf('=== deployment on the slab ===\n');
  fprintf('%-11s %5s %9s %8s %9s %9s %9s %11s\n', 'closure', 'L [m]', 'recovery', 'bt [d]', 'bt [PVI]', 'wc 0.5 [d]', 'wc 0.8 [d]', 'balance');
  D = struct([]); q = 0;
  for il = 1:numel(Ls)
    for im = 1:3
      o = mincFieldEval(struct('mode',modes{im},'L',Ls(il),'nout',600,'PVI',PVI));
      q = q + 1; D(q).mode = modes{im}; D(q).L = Ls(il); D(q).rec = o.recovery; D(q).bt = o.bt_days; %#ok<*AGROW>
      D(q).btPVI = o.bt_PVI; D(q).t = o.t/86400; D(q).wc = o.wc; D(q).recT = o.rec; D(q).qO = o.qO*86400;
      D(q).mb = o.mbWaterRel; D(q).Lambda = o.Lambda; D(q).J = o.J;
      D(q).t50 = firstAbove(D(q).t, o.wc, 0.5); D(q).t80 = firstAbove(D(q).t, o.wc, 0.8);
      fprintf('%-11s %5g %9.4f %8.1f %9.4f %9.0f %9.0f %11.1e\n', modes{im}, Ls(il), o.recovery, o.bt_days, ...
              o.bt_PVI, D(q).t50, D(q).t80, o.mbWaterRel);
    end
  end
  rec = reshape([D.rec], 3, []);
  fprintf('single-rate minus multirate at 1, 3, 8, 20 m: %s points\n', mat2str(round(100*(rec(1,:)-rec(3,:)),2)));
  fprintf('shells minus multirate                      : %s points\n', mat2str(round(100*(rec(2,:)-rec(3,:)),2)));
  fprintf('spread over the spacing: single-rate %.3f, shells %.3f, multirate %.3f\n', ...
          max(rec(1,:))-min(rec(1,:)), max(rec(2,:))-min(rec(2,:)), max(rec(3,:))-min(rec(3,:)));
  % shells with other numbers of shells, at 3 m
  for J = [3 15 31]
    o = mincFieldEval(struct('mode','shells','J',J,'L',3,'nout',600,'PVI',PVI));
    fprintf('shells, J = %2d, L = 3 m: recovery %.4f\n', J, o.recovery);
    D(end+1).mode = sprintf('shells%d', J); D(end).L = 3; D(end).rec = o.recovery; D(end).J = J;
  end
  save('-v7','results/res_slab_deploy.mat','D');
end

if doAll || strcmpi(stage,'stress')
  fprintf('\n=== prescribed uniform effective stress, L = 3 m ===\n');
  sig = [0 7.5 15 22.5 30];
  fprintf('%8s %10s %10s %10s %12s %12s %10s\n', 'stress', 'both', 'porosity', 'rates', 'zero-PV ref', 'oil [m3]', 'omega');
  S = struct([]);
  for i = 1:numel(sig)
    a = mincFieldEval(struct('sigEff',sig(i),'PVI',PVI));                                % both
    b = mincFieldEval(struct('sigEff',sig(i),'gc',0,'PVI',PVI));                         % closed porosity only
    c = mincFieldEval(struct('sigEff',0,'kappa',exp(-0.03*sig(i)),'PVI',PVI));           % slowed rates only
    d = mincFieldEval(struct('sigEff',sig(i),'PVI',PVI,'pvRef','zero'));                 % same injected volume as at zero stress
    S(i).sig = sig(i); S(i).both = a.recovery; S(i).poro = b.recovery; S(i).rates = c.recovery;
    S(i).zeroRef = d.recovery; S(i).cumO = a.cumO; S(i).cumOzero = d.cumO; S(i).omega = a.omega;
    S(i).OOIP = a.OOIP; S(i).aper = a.aperture_um; S(i).kfR = a.kf_ratio;
    fprintf('%8.1f %10.4f %10.4f %10.4f %12.4f %12.1f %10.4f\n', sig(i), a.recovery, b.recovery, c.recovery, d.recovery, a.cumO, a.omega);
  end
  fprintf('0 to 30 MPa: both %+.2f, porosity alone %+.2f, rates alone %+.2f points; sum of the two %+.2f\n', ...
          100*(S(end).both-S(1).both), 100*(S(end).poro-S(1).poro), 100*(S(end).rates-S(1).rates), ...
          100*(S(end).poro+S(end).rates-2*S(1).both));
  fprintf('with the injected volume fixed at 3.5 zero-stress pore volumes: %+.2f points; oil produced %.0f against %.0f m3\n', ...
          100*(S(end).zeroRef-S(1).zeroRef), S(end).cumOzero, S(1).cumOzero);
  % the fracture permeability alone changes nothing under rate control
  o1 = mincFieldEval(struct('kf0',400,'PVI',PVI)); o2 = mincFieldEval(struct('kf0',40,'PVI',PVI));
  fprintf('fracture permeability 400 against 40 mD at fixed porosity: recovery difference %.1e\n', o2.recovery - o1.recovery);
  kfCheck = o2.recovery - o1.recovery;
  % single-rate closure under the same stress
  for i = [1 numel(sig)]
    o = mincFieldEval(struct('mode','singlerate','sigEff',sig(i),'PVI',PVI));
    S(i).single = o.recovery;
  end
  fprintf('single-rate closure, 0 to 30 MPa: %+.2f points\n', 100*(S(end).single-S(1).single));
  save('-v7','results/res_slab_stress.mat','S','kfCheck');
end

if doAll || strcmpi(stage,'timing')
  fprintf('\n=== cost of the transfer ===\n');
  cfg = { 'fracture flow, no transfer', struct('mode','notransfer')
          'single rate',                struct('mode','singlerate')
          'multirate, 15 modes',        struct('mode','multirate')
          'nested shells, J = 7',       struct('mode','shells','J',7)
          'nested shells, J = 15',      struct('mode','shells','J',15) };
  nrep = 11; nc = size(cfg,1);
  wall = zeros(nrep,nc); cpu = zeros(nrep,nc); nsub = zeros(1,nc);
  mincFieldEval(struct('mode','multirate','PVI',PVI));       % warm up
  for k = 1:nrep
    ord = circshift(1:nc, k-1);                              % rotate the order
    for j = ord
      P = cfg{j,2}; P.PVI = PVI;
      c0 = cputime; t0 = tic; o = mincFieldEval(P); wall(k,j) = toc(t0); cpu(k,j) = cputime - c0;
      nsub(j) = o.nsub;
    end
  end
  med = median(wall); q1 = quantile(wall,0.25); q3 = quantile(wall,0.75);
  medc = median(cpu);
  fprintf('%-28s %10s %16s %10s %10s %10s\n', 'configuration', 'median [s]', 'quartiles [s]', 'over base', 'cpu [s]', 'sub-steps');
  for j = 1:nc
    fprintf('%-28s %10.2f %7.2f to %5.2f %9.1f%% %10.2f %10d\n', cfg{j,1}, med(j), q1(j), q3(j), 100*(med(j)-med(1))/med(1), medc(j), nsub(j));
  end
  % paired overheads, repeat by repeat, so that drift of the machine cancels
  ov = 100*(wall - wall(:,1))./wall(:,1);
  fprintf('overhead per repeat, median and range: ');
  for j = 2:nc, fprintf('%s %.0f%% (%.0f to %.0f)  ', cfg{j,1}, median(ov(:,j)), min(ov(:,j)), max(ov(:,j))); end
  fprintf('\n');
  env = struct('matlab', version, 'computer', computer, 'threads', maxNumCompThreads, 'nrep', nrep);
  fprintf('MATLAB %s, %s, %d computational threads, %d repeats\n', env.matlab, env.computer, env.threads, nrep);
  names = cfg(:,1);
  save('-v7','results/res_slab_timing.mat','wall','cpu','nsub','names','env','ov');
end
fprintf('\nrun_slab_cases(%s) finished\n', stage);
end

function tt = firstAbove(td, wc, lvl)
i = find(wc(:) >= lvl, 1);
if isempty(i), tt = NaN; else, tt = td(i); end
end
