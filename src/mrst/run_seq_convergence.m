function run_seq_convergence(nmax)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% GRID AND TIME-STEP CONVERGENCE OF THE SEQUENTIAL SOLVER ON THE SLAB CASE.
%
% The recovery of the two closures, and the gap between them, on areal grids
% from 21 x 21 to nmax x nmax cells of the 210 x 210 x 1 m slab, at 3.5 pore
% volumes injected. The transport sub-step follows the Courant limit, so the
% time step refines with the grid; the Courant number and the pressure-update
% threshold are varied separately on the two coarsest grids.
%
% run_seq_convergence('summary') prints the tables from the stored runs.
%
% Needs MRST. Writes results/res_seq_convergence.mat after every run.

if nargin < 1, nmax = 84; end
if ischar(nmax)                                   % 'summary': print the stored study
  pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath')))); cd(pkgRoot);
  S = load('results/res_seq_convergence.mat'); summarize(S.C); return;
end
pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
r = mrst_root(); run(fullfile(r,'startup.m'));
mrstModule add ad-core ad-props ad-blackoil incomp

grids = [21 31 42 63 84 126 168];
grids = grids(grids <= nmax);
modes = {'multirate','singlerate'};
C = struct([]); q = 0;
fprintf('%-11s %5s %6s %7s %10s %9s %9s %10s %8s\n', 'closure', 'n', 'cfl', 'dSp', ...
        'recovery', 'bt [d]', 'bt [PVI]', 'sub-steps', 'time [s]');
% (a) Courant number and pressure-update threshold on the two coarsest grids
for n = [21 42]
  vs = {[0.9 0.002], [0.45 0.002], [0.225 0.002], [0.9 0.01], [0.9 0]};
  if n > 21, vs = vs(1:4); end                    % a pressure solve at every sub-step is tried on the coarsest grid only
  for v = vs
    for im = 1:2
      q = q + 1; C = runOne(C, q, modes{im}, n, v{1}(1), v{1}(2), 'a');
    end
  end
  save('-v7','results/res_seq_convergence.mat','C');
end
% (b) the grid sequence at the default Courant number and threshold
for n = grids
  for im = 1:2
    q = q + 1; C = runOne(C, q, modes{im}, n, 0.9, 0.002, 'b');
  end
  save('-v7','results/res_seq_convergence.mat','C');
end

save('-v7','results/res_seq_convergence.mat','C');
summarize(C);
fprintf('\nSaved: res_seq_convergence.mat\n');
end

function summarize(C)
% the grid sequence, the gap between the closures and its Richardson limit from the three finest grids
isB = strcmp({C.part},'b');
nB = unique([C(isB).n]);
fprintf('\n%6s %12s %12s %10s %10s\n', 'n', 'multirate', 'single-rate', 'gap [pts]', 'sub-steps');
gap = zeros(size(nB)); mu = gap; sr = gap;
for i = 1:numel(nB)
  a = C(isB & [C.n]==nB(i) & strcmp({C.mode},'multirate'));
  b = C(isB & [C.n]==nB(i) & strcmp({C.mode},'singlerate'));
  if isempty(a) || isempty(b), nB = nB(1:i-1); gap = gap(1:i-1); mu = mu(1:i-1); sr = sr(1:i-1); break; end
  mu(i) = a.rec; sr(i) = b.rec; gap(i) = 100*(b.rec - a.rec);
  fprintf('%6d %12.6f %12.6f %10.4f %10d\n', nB(i), mu(i), sr(i), gap(i), a.nsub);
end
if numel(nB) >= 3
  [gInf, ord] = richardson(nB(end-2:end), gap(end-2:end));
  [mInf, om]  = richardson(nB(end-2:end), mu(end-2:end));
  [sInf, os]  = richardson(nB(end-2:end), sr(end-2:end));
  fprintf('Richardson, three finest grids: gap %.4f (order %.2f), multirate %.6f (%.2f), single-rate %.6f (%.2f)\n', ...
          gInf, ord, mInf, om, sInf, os);
  fprintf('finest grid minus Richardson limit: multirate %+.2e, single-rate %+.2e, gap %+.4f points\n', mu(end)-mInf, sr(end)-sInf, gap(end)-gInf);
end
isA = strcmp({C.part},'a');
fprintf('\nCourant number and pressure threshold:\n');
for c = C(isA)
  fprintf('   %-11s n %3d cfl %.3f dSp %.3f: recovery %.6f, %d pressure solves, %.1f s\n', c.mode, c.n, c.cfl, c.dSp, c.rec, c.npres, c.time);
end
end

function C = runOne(C, q, mode, n, cfl, dSp, part)
tic;
o = mincFieldEval(struct('mode',mode,'nx',n,'ny',n,'cfl',cfl,'dSp',dSp,'nout',600,'PVI',3.5));
el = toc;
C(q).part = part; C(q).mode = mode; C(q).n = n; C(q).cfl = cfl; C(q).dSp = dSp;
C(q).rec = o.recovery; C(q).bt = o.bt_days; C(q).btPVI = o.bt_PVI; C(q).nsub = o.nsub;
C(q).npres = o.npres; C(q).mb = o.mbWaterRel; C(q).time = el;
C(q).t = o.t; C(q).wc = o.wc; C(q).recT = o.rec;
fprintf('%-11s %5d %6.3f %7.3f %10.6f %9.3f %9.4f %10d %8.1f\n', mode, n, cfl, dSp, ...
        o.recovery, o.bt_days, o.bt_PVI, o.nsub, el);
end

function [fInf, p] = richardson(n, f)
% limit and observed order from three grids with spacings h = 1/n (not
% necessarily in a constant ratio): solve f = fInf + c h^p by a search on p
h = 1./n(:); f = f(:);
obj = @(p) resid(p, h, f);
ps = linspace(0.2, 4, 3801); r = arrayfun(obj, ps);
[~, i] = min(abs(r)); p = ps(i);
A = [ones(2,1) h(2:3).^p]; x = A\f(2:3); fInf = x(1);
end

function r = resid(p, h, f)
A = [ones(2,1) h(2:3).^p]; x = A\f(2:3);
r = x(1) + x(2)*h(1)^p - f(1);
end
