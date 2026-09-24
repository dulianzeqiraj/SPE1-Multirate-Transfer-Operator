function run_minc_baselines()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% THREE THINGS THE REVIEWERS ASK FOR ON THE FIELD CASE.
%
% (A) The water breakthrough at a resolved output. In the published run the
%     output grid is 60 steps over 3.5 pore volumes injected, so one step is
%     0.0583 PVI and the reported move from two days to four is a single output
%     step. Here the output is refined by a factor of ten.
%
% (B) A comparison against the MINC of Pruess and Narasimhan with shell volumes
%     and conductances derived from the block geometry, which is the physically
%     derived baseline Reviewer 1 asks for. The article compares only against the
%     single-rate Kazemi closure.
%
% (C) The cost breakdown Reviewer 1 asks for: fracture flow alone, then the
%     single-rate transfer, the learned multirate transfer and the nested shells
%     on top of it.
%
% The first block re-checks that the published numbers still come out after the
% code changes these runs needed.

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
r = mrst_root(); run(fullfile(r,'startup.m'));
mrstModule add ad-core ad-props ad-blackoil incomp

fprintf('=== PARITY AFTER THE CODE CHANGES ===\n');
a = mincFieldEval(struct('mode','multirate'));
b = mincFieldEval(struct('mode','singlerate'));
fprintf('multirate  %.6f (published 0.52679, difference %.2e)\n', a.recovery, a.recovery-0.52679);
fprintf('singlerate %.6f (published 0.67459, difference %.2e)\n', b.recovery, b.recovery-0.67459);
fprintf('operator gap %.4f %%OOIP (published 14.7799)\n', 100*(b.recovery-a.recovery));

fprintf('\n=== (A) BREAKTHROUGH AT A RESOLVED OUTPUT ===\n');
fprintf('one output step is %.5f PVI at nout = 60 and %.5f PVI at nout = 600\n', 3.5/60, 3.5/600);
fprintf('%-12s %6s %10s %12s %12s %12s\n','mode','L [m]','nout','bt [PVI]','bt [days]','recovery');
BT = struct([]); q = 0;
for L = [2 sqrt(40/7.5) 6 20]
  for md = {'singlerate','multirate','shells'}
    for nout = [60 600]
      o = mincFieldEval(struct('mode',md{1},'L',L,'nout',nout,'PVI',3.5));
      q = q + 1;
      BT(q).mode = md{1}; BT(q).L = L; BT(q).nout = nout;
      BT(q).btPVI = o.bt_PVI; BT(q).btD = o.bt_days; BT(q).rec = o.recovery;
      fprintf('%-12s %6.2f %10d %12.5f %12.2f %12.5f\n', ...
              md{1}, L, nout, o.bt_PVI, o.bt_days, o.recovery);
    end
  end
end

fprintf('\n=== (B) AGAINST THE PHYSICALLY DERIVED MINC SHELLS ===\n');
fprintf('%-28s %10s %12s %12s %12s\n','closure','J','recovery','bt [PVI]','%%OOIP vs multirate');
ref = mincFieldEval(struct('mode','multirate','nout',600,'PVI',3.5));
SH = struct([]); q = 0;
rows = { 'single-rate (Kazemi)', 'singlerate', 1
         'learned multirate (parallel)', 'multirate', 7
         'MINC shells (Pruess)', 'shells', 3
         'MINC shells (Pruess)', 'shells', 7
         'MINC shells (Pruess)', 'shells', 15
         'MINC shells (Pruess)', 'shells', 31 };
for i = 1:size(rows,1)
  o = mincFieldEval(struct('mode',rows{i,2},'J',rows{i,3},'nout',600,'PVI',3.5));
  q = q + 1; SH(q).name = rows{i,1}; SH(q).J = rows{i,3};
  SH(q).rec = o.recovery; SH(q).bt = o.bt_PVI;
  fprintf('%-28s %10d %12.5f %12.5f %12.2f\n', ...
          rows{i,1}, rows{i,3}, o.recovery, o.bt_PVI, 100*(o.recovery-ref.recovery));
end

fprintf('\n=== (C) COST BREAKDOWN ===\n');
fprintf('%-30s %10s %10s %12s\n','configuration','time [s]','sub-steps','over base');
tb = 0;
for md = {'notransfer','singlerate','multirate','shells'}
  tic; o = mincFieldEval(struct('mode',md{1},'nout',60,'PVI',3.5)); t = toc;
  if strcmp(md{1},'notransfer'), tb = t; end
  fprintf('%-30s %10.1f %10d %11.1f%%\n', md{1}, t, o.nsub, 100*(t-tb)/tb);
end
fprintf('the stress coupling adds no cost to this solve, because the closure enters\n');
fprintf('as a parameter; its cost is the poroelastic solve of run_fixedstress_poro\n');

save('-v7','results/res_minc_baselines.mat','BT','SH');
fprintf('\nSaved: res_minc_baselines.mat\n');
end
