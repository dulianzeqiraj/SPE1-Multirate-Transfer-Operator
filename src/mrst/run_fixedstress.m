function run_fixedstress()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% DYNAMIC FIXED-STRESS SPLIT with stress-dependent transfer (Barton-Bandis).
% A dual-continuum reservoir is depleted through a well. As pore pressure
% declines, the effective stress rises (fixed-stress coupling), the fracture
% closes by Barton-Bandis (cubic-law permeability drop -> lower well index),
% and the matrix-fracture transfer slows (compaction). The flow and the
% mechanics are coupled by the sequential fixed-stress split; we verify the
% split converges, and compare a stress-aware run to a stress-blind one.
%
% Runs in MATLAB or GNU Octave.

% ---------------- parameters ----------------
% Make the package self-locating: resolve the package root from this file's
% own location, add the code folders to the path, and ensure the output
% folders exist, so the script runs from any current directory.
pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
if ~exist('figures','dir'), mkdir('figures'); end
p0=300; pbhp=100;                 % initial and bottomhole pressure [bar]
sig0=10;                          % initial effective stress [MPa]
biot=0.1;                         % bar->MPa effective-stress coupling (Biot)
phif=0.5; phim=4.0;               % lumped storage (fracture, matrix)
lam0=0.08; PI0=0.05;              % transfer transmissibility, well index (unstressed)
gc=0.03;                          % matrix compaction modulus [1/MPa]
b0=200; vm=150; Kni=0.08;         % Barton-Bandis aperture[um], closure, stiffness
dt=1; nstep=250;
sigOf=@(pf) sig0 + biot*(p0-pf);
lamOf=@(sg) lam0*exp(-gc*(sg-sig0));
bbAper=@(sg) b0 - sg./(Kni + sg/vm);
PIOf =@(sg) PI0*(bbAper(sg)/b0).^3;

% ---------------- (A) fixed-stress split convergence (one representative step) ----------------
pf=200; pm=260;                    % mid-depletion state
[~,~,resHist]=stepFS(pf,pm,pf,pm,dt,phif,phim,pbhp,sigOf,lamOf,PIOf,1);
fprintf('=== FIXED-STRESS SPLIT CONVERGENCE (representative step) ===\n');
fprintf('split-iteration residual: '); fprintf('%.2e ', resHist); fprintf('\n');
rate = resHist(end)/resHist(end-1);
fprintf('geometric contraction factor ~ %.3f, converged in %d iterations\n', rate, numel(resHist));

% ---------------- (B) full depletion: stress-aware vs stress-blind ----------------
for mode = [1 0]                   % 1 = stress-aware, 0 = stress-blind
  pf=p0; pm=p0; Q=0; t=zeros(nstep,1); PF=zeros(nstep,1); SG=zeros(nstep,1);
  KF=zeros(nstep,1); QC=zeros(nstep,1);
  for n=1:nstep
    [pf,pm]=stepFS(pf,pm,pf,pm,dt,phif,phim,pbhp,sigOf,lamOf,PIOf,mode);
    sg=mode*sigOf(pf)+(1-mode)*sig0;
    Q = Q + PIOf(sg)*(pf-pbhp)*dt;
    t(n)=n*dt; PF(n)=pf; SG(n)=sg; KF(n)=(bbAper(sg)/b0)^3; QC(n)=Q;
  end
  if mode==1, A=struct('t',t,'PF',PF,'SG',SG,'KF',KF,'QC',QC);
  else,       B=struct('t',t,'PF',PF,'SG',SG,'KF',KF,'QC',QC); end
end
dQ = (B.QC(end)-A.QC(end))/A.QC(end);
fprintf('\n=== DEPLETION: stress-aware vs stress-blind ===\n');
fprintf('final pressure: stress-aware=%.1f bar, stress-blind=%.1f bar\n', A.PF(end), B.PF(end));
fprintf('effective stress rose %.1f -> %.1f MPa; fracture perm ratio -> %.3f (Barton-Bandis)\n', ...
        A.SG(1), A.SG(end), A.KF(end));
fprintf('cumulative production: stress-aware=%.2f, stress-blind=%.2f\n', A.QC(end), B.QC(end));
fprintf('stress-blind OVERestimates cumulative production by %.1f%%\n', 100*dQ);

R.A=A; R.B=B; R.resHist=resHist;
save('-v7','results/res_fixedstress.mat','R');
fprintf('\nSaved: res_fixedstress.mat\n');
end

% ===== one fully-coupled timestep by the sequential fixed-stress split =====
function [pf,pm,resHist]=stepFS(pf0,pm0,pfg,pmg,dt,phif,phim,pbhp,sigOf,lamOf,PIOf,mode)
% Picard fixed-stress iteration: freeze effective stress -> solve 2x2 flow ->
% update stress from new pressure -> repeat. (mode=0: stress held at initial.)
pf=pfg; pm=pmg; resHist=[];
for it=1:50
  if mode==1, sg=sigOf(pf); else, sg=sigOf(0)*0+10; end   % stress-blind fixes sigma'=sig0=10
  lam=lamOf(sg); PI=PIOf(sg);
  % backward-Euler flow, stress frozen:
  %  (phif/dt+lam+PI) pf - lam pm = phif/dt pf0 + PI pbhp
  %  -lam pf + (phim/dt+lam) pm   = phim/dt pm0
  a11=phif/dt+lam+PI; a12=-lam; a21=-lam; a22=phim/dt+lam;
  r1=phif/dt*pf0+PI*pbhp; r2=phim/dt*pm0;
  det=a11*a22-a12*a21;
  pfn=( a22*r1 - a12*r2)/det;
  pmn=(-a21*r1 + a11*r2)/det;
  res=abs(pfn-pf)+abs(pmn-pm);
  resHist(end+1)=max(res,1e-16);
  pf=pfn; pm=pmn;
  if res<1e-12, break; end
end
end
