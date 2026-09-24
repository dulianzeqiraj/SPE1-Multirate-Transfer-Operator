function run_fixedstress_poro(p0MPa)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% THE FIXED-STRESS SPLIT ON A DISCRETIZED POROELASTIC PROBLEM.
%
% run_fixedstress.m, which produced the contraction factor of 0.011 reported in
% the article, has no grid and no mechanics: it is a 2 by 2 system in two lumped
% pressures with the effective stress updated by the algebraic relation
% sigma' = sigma'_0 + alpha (p_0 - p). Its Picard iteration does contract, but
% that number describes a scalar map, not the fixed-stress split of Kim, Tchelepi
% and Juanes (2011) applied to a poroelastic problem, and Reviewer 1 asks for the
% grid, time-step and material sensitivity of the convergence, which a model
% without a grid cannot answer.
%
% Here the mechanics is discretized by the multipoint stress approximation and
% the flow by the multipoint flux approximation, both from the fvbiot module of
% MRST (Nordbotten, SIAM J. Numer. Anal. 54(2) 942-968; Keilegavlen and
% Nordbotten, Int. J. Num. Meth. Eng. 2017), which also supplies the Biot
% coupling operators gradP and divD and the discretization stabilization.
%
% Backward Euler over one step, with u_p, p_p the previous state:
%
%   mechanics :  A u - alpha gradP p = f_mech
%   flow      :  alpha divD (u - u_p) + S (p - p_p) + dt Aflow p = 0
%                S = alpha^2 stabDelta + c_f V
%
% Two splits are compared, both iterating flow then mechanics:
%   drained      : no extra term, only conditionally stable
%   fixed stress : beta = alpha^2 / K_dr per unit volume added on both sides of
%                  the flow solve, which leaves the fixed point unchanged and
%                  damps the iteration, and is unconditionally convergent
% K_dr = lambda + mu is the drained bulk modulus in plane strain.
%
% The converged solution is checked against the direct monolithic solve, and the
% residual is measured per block against that block's own scale, because the
% combined norm is dominated by the mechanical load and hides a pressure error.

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
r = mrst_root(); run(fullfile(r,'startup.m'));
mrstModule add fvbiot

if nargin < 1 || isempty(p0MPa), p0MPa = 1; end
ref = struct('n',16,'Lx',10,'Ly',10,'E',1e9,'nu',0.25,'alpha',1.0, ...
             'perm',1e-14,'mu_f',1e-3,'cf',1e-9,'dt',1e3,'p0',p0MPa*1e6, ...
             'load',-max(p0MPa,1)*1e6);
disp(['initial overpressure ' num2str(p0MPa) ' MPa, top load ' num2str(max(p0MPa,1)) ' MPa']);

fprintf('=== VERIFICATION AGAINST THE MONOLITHIC SOLVE (grid 16x16, dt 1e3 s) ===\n');
for sp = {'fixedstress','drained'}
  o = fsStep(ref, sp{1});
  fprintf('%-13s %3d iterations, contraction %7.4f, error against monolithic: p %.2e, u %.2e\n', ...
          sp{1}, o.iters, o.rate, o.errP, o.errU);
  fprintf('              residual: '); fprintf('%.1e ', o.res(1:min(8,end))); fprintf('\n');
end

fprintf('\n=== CONTRACTION AGAINST GRID REFINEMENT (dt 1e3 s) ===\n');
fprintf('%8s | %-28s | %-28s\n','cells','fixed stress','drained');
fprintf('%8s | %6s %10s %10s | %6s %10s %10s\n','', 'iters','rate','err p','iters','rate','err p');
G1 = []; RH = struct('label',{},'res',{});
for n = [8 12 16 24 32]
  P = ref; P.n = n;
  a = fsStep(P,'fixedstress'); b = fsStep(P,'drained');
  fprintf('%8d | %6d %10.4f %10.1e | %6d %10.4f %10.1e\n', ...
          n*n, a.iters, a.rate, a.errP, b.iters, b.rate, b.errP);
  G1 = [G1; n*n a.iters a.rate a.errP b.iters b.rate b.errP]; %#ok<AGROW>
  if any(n == [8 16 32])
    RH(end+1) = struct('label', sprintf('Fixed stress, %d cells', n*n), 'res', a.res); %#ok<AGROW>
  end
end
% the two contrasting cases the text quotes, kept for the figure
od = fsStep(ref,'drained');
RH(end+1) = struct('label','Drained, reference rock','res',od.res);
Ps = ref; Ps.E = 1e8; osoft = fsStep(Ps,'drained');
RH(end+1) = struct('label','Drained, soft rock','res',osoft.res);

fprintf('\n=== CONTRACTION AGAINST TIME STEP (grid 16x16) ===\n');
fprintf('%10s | %6s %10s %10s | %6s %10s %10s\n','dt [s]','iters','rate','err p','iters','rate','err p');
G2 = [];
for dt = [1e1 1e2 1e3 1e4 1e5 1e6]
  P = ref; P.dt = dt;
  a = fsStep(P,'fixedstress'); b = fsStep(P,'drained');
  fprintf('%10.0e | %6d %10.4f %10.1e | %6d %10.4f %10.1e\n', ...
          dt, a.iters, a.rate, a.errP, b.iters, b.rate, b.errP);
  G2 = [G2; dt a.iters a.rate a.errP b.iters b.rate b.errP]; %#ok<AGROW>
end

fprintf('\n=== CONTRACTION AGAINST MATERIAL PARAMETERS ===\n');
fprintf('%-32s | %6s %10s | %6s %10s\n','case','iters','rate','iters','rate');
cases = { 'reference', struct()
          'Biot coefficient 0.6', struct('alpha',0.6)
          'Biot coefficient 0.8', struct('alpha',0.8)
          'Youngs modulus 1e8 Pa, soft', struct('E',1e8)
          'Youngs modulus 1e10 Pa, stiff', struct('E',1e10)
          'Poisson ratio 0.10', struct('nu',0.10)
          'Poisson ratio 0.40', struct('nu',0.40)
          'permeability 1e-16 m2', struct('perm',1e-16)
          'permeability 1e-12 m2', struct('perm',1e-12)
          'fluid compressibility 1e-11', struct('cf',1e-11)
          'fluid compressibility 1e-8', struct('cf',1e-8) };
G3 = struct([]);
for i = 1:size(cases,1)
  P = ref; f = fieldnames(cases{i,2});
  for k = 1:numel(f), P.(f{k}) = cases{i,2}.(f{k}); end
  a = fsStep(P,'fixedstress'); b = fsStep(P,'drained');
  fprintf('%-32s | %6d %10.4f | %6d %10.4f\n', cases{i,1}, a.iters, a.rate, b.iters, b.rate);
  G3(i).name = cases{i,1}; G3(i).fs = [a.iters a.rate]; G3(i).dr = [b.iters b.rate];
end
nfs = sum(arrayfun(@(s) s.fs(2) >= 1 || s.fs(1) >= 200, G3));
ndr = sum(arrayfun(@(s) s.dr(2) >= 1 || s.dr(1) >= 200, G3));
fprintf('cases in which the split fails to contract: fixed stress %d of %d, drained %d of %d\n', ...
        nfs, numel(G3), ndr, numel(G3));

fprintf('\n=== CONSOLIDATION WITH THE FRACTURE PERMEABILITY FOLLOWING THE APERTURE ===\n');
P = ref; P.dt = 2e3; P.nstep = 12;
D = depletion(P);
fprintf('%6s %13s %13s %14s %10s %8s %10s\n', ...
        'step','mean p [MPa]','sigma [MPa]','aperture [um]','kf/kf0','iters','rate');
for s = 1:numel(D.pm)
  fprintf('%6d %13.4f %13.4f %14.2f %10.4f %8d %10.4f\n', ...
          s, D.pm(s)/1e6, D.sig(s)/1e6, D.bap(s), D.kfr(s), D.iters(s), D.rate(s));
end
fprintf('contraction over the sequence: min %.4f, max %.4f, mean %.4f\n', ...
        min(D.rate), max(D.rate), mean(D.rate));

save('-v7',sprintf('results/res_fs_poro_p%03d.mat',round(p0MPa)),'G1','G2','G3','D','ref','RH');
fprintf('\nSaved: res_fs_poro.mat\n');
end

% ================================================================
function o = fsStep(P, splitType)
[md, mf, bcv, V, nc, nd] = assemble(P);
p_p = P.p0*ones(nc,1); u_p = zeros(nd*nc,1);
o = fsSolve(P, splitType, md, mf, bcv, V, nc, nd, p_p, u_p, true);
end

function o = fsSolve(P, splitType, md, mf, bcv, V, nc, nd, p_p, u_p, wantMono)
alpha = P.alpha;
S  = alpha^2*md.stabDelta + P.cf*spdiags(V,0,nc,nc);
Af = P.dt*mf.A;
fmech = -md.div*md.boundStress*bcv;
ffl = alpha*md.divD*u_p + S*p_p;

uM = []; pM = [];
if wantMono
  K = [md.A, -alpha*md.gradP; alpha*md.divD, S + Af];
  sol = K\[fmech; ffl];
  uM = sol(1:nd*nc); pM = sol(nd*nc+1:end);
end

Kdr = P.E*P.nu/((1+P.nu)*(1-2*P.nu)) + P.E/(2*(1+P.nu));   % plane strain
switch lower(splitType)
  case 'fixedstress', beta = alpha^2/Kdr;
  case 'drained',     beta = 0;
  otherwise, error('unknown split');
end
Bfs = beta*spdiags(V,0,nc,nc);
Lflow = S + Af + Bfs;

u = u_p; p = p_p; res = [];
sm = max(norm(fmech),eps); sf = max(norm(ffl),eps);
for it = 1:200
  p = Lflow\(ffl - alpha*md.divD*u + Bfs*p);
  u = md.A\(fmech + alpha*md.gradP*p);
  rm = md.A*u - alpha*md.gradP*p - fmech;
  rf = alpha*md.divD*u + (S + Af)*p - ffl;
  res(end+1) = max(norm(rm)/sm, norm(rf)/sf); %#ok<AGROW>
  if res(end) < 1e-13, break; end
  if res(end) > 1e6, break; end
end
k = numel(res);
if k >= 3
  q = res(2:end)./res(1:end-1);
  q = q(isfinite(q) & q > 0);
  rate = exp(mean(log(q)));
else
  rate = NaN;
end
o = struct('iters',k,'rate',rate,'res',res,'p',p,'u',u);
if wantMono
  o.errP = norm(p-pM)/max(norm(pM),eps);
  o.errU = norm(u-uM)/max(norm(uM),eps);
else
  o.errP = NaN; o.errU = NaN;
end
end

% ================================================================
function D = depletion(P)
% the pressure falls by consolidation, the effective stress rises by the Terzaghi
% relation, the Barton-Bandis law closes the aperture, the cubic law scales the
% fracture permeability, and the next step is discretized with that permeability
b0 = 200; vmR = 0.75; Kni = 0.08; sig0 = 10e6;
nstep = P.nstep;
D = struct('pm',zeros(nstep,1),'sig',zeros(nstep,1),'bap',zeros(nstep,1), ...
           'kfr',zeros(nstep,1),'rate',zeros(nstep,1),'iters',zeros(nstep,1));
Pk = P;
[md, mf, bcv, V, nc, nd] = assemble(Pk);
p_p = P.p0*ones(nc,1); u_p = zeros(nd*nc,1);
for s = 1:nstep
  o = fsSolve(Pk, 'fixedstress', md, mf, bcv, V, nc, nd, p_p, u_p, false);
  pm = mean(o.p);
  sig = sig0 + P.alpha*(P.p0 - pm);
  sMPa = sig/1e6; vm = vmR*b0;
  dv = sMPa/(Kni + sMPa/vm);
  bap = max(b0 - dv, 0.25*b0);
  kfr = (bap/b0)^3;
  D.pm(s)=pm; D.sig(s)=sig; D.bap(s)=bap; D.kfr(s)=kfr;
  D.rate(s)=o.rate; D.iters(s)=o.iters;
  p_p = o.p; u_p = o.u;                       % carry BOTH states
  Pk.perm = P.perm*kfr;                       % the closing fracture next step
  [~, mf] = assemble(Pk);                     % only the flow operator changes
end
end

% ================================================================
function [md, mf, bcv, V, nc, nd] = assemble(P)
G = computeGeometry(cartGrid([P.n P.n],[P.Lx P.Ly]));
nc = G.cells.num; nd = G.griddim; V = G.cells.volumes;
mu  = P.E/(2*(1+P.nu))*ones(nc,1);
lam = P.E*P.nu/((1+P.nu)*(1-2*P.nu))*ones(nc,1);
constit = shear_normal_stress(nc, nd, mu, lam, 0*mu);
fb = find(any(G.faces.neighbors==0,2));
fc = G.faces.centroids; tol = 1e-9;
isTop = abs(fc(:,2)-P.Ly) < tol;
bcm = addBC([], fb(~isTop(fb)), 'pressure', 0);      % rollers on sides and bottom
md = mpsa(G, constit, [], 'invertBlocks','matlab', 'bc', bcm);
bcv = zeros(nd*G.faces.num,1);
topf = fb(isTop(fb));
bcv(nd*topf) = P.load*G.faces.areas(topf);          % vertical load on the top
bcf = addBC([], topf, 'pressure', 0);               % drained at the top
rock.perm = (P.perm/P.mu_f)*ones(nc,1);
mf = mpfa(G, rock, [], 'invertBlocks','matlab', 'bc', bcf);
end
