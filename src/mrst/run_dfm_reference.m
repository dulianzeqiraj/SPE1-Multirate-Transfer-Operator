function run_dfm_reference()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% INDEPENDENT FINE-GRID DFM REFERENCE (MRST, resolved fractures).
% A 2D reservoir with a resolved high-permeability fracture band embedded in
% matrix is waterflooded. The matrix-fracture transfer is computed from first
% principles (Darcy + capillarity in resolved cells) with NO assumed transfer
% function. We extract the true transfer response and test whether a single-rate
% (Kazemi) or a multirate memory operator reproduces it -- an out-of-sample check
% against ground truth we did not construct from the operator.
%
% Set MRST_ROOT to your MRST install to run in MATLAB.
% Make the package self-locating: resolve the package root from this file's
% own location, add the code folders to the path, and ensure the output
% folders exist, so the script runs from any current directory.
pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
if ~exist('figures','dir'), mkdir('figures'); end
MRST_ROOT = mrst_root();
run(fullfile(MRST_ROOT,'startup.m'));
mrstModule add ad-blackoil ad-core ad-props

% ---------------- resolved 2D grid with a fracture band ----------------
nx=40; ny=81; fr=41; G=computeGeometry(cartGrid([nx ny],[40 4]*meter));  % thin, fine matrix
k=2*milli*darcy*ones(G.cells.num,1); poro=0.10*ones(G.cells.num,1);
row = ceil((1:G.cells.num).'/nx);
frac = (row==fr);                          % central resolved fracture (fine y -> imbibition resolved)
k(frac)=10*darcy; poro(frac)=0.5;          % highly conductive -> fills fast/uniform
rock=makeRock(G,k,poro);
fluid=initSimpleADIFluid('phases','WO','mu',[1 3]*centi*poise,'rho',[1000 800],'n',[2 2]);
fluid.pcOW=@(sw) 100*psia*(1-sw);          % strong capillary imbibition drive
model=TwoPhaseOilWaterModel(G,rock,fluid); model=model.validateModel();
st=initResSol(G,100*barsa,[0.1 0.9]); st.wellSol=initWellSolAD([],model,st);
W=addWell([],G,rock,1+nx*(fr-1),'type','rate','val',2*meter^3/day,'comp_i',[1 0],'name','I');
W=addWell(W,G,rock,nx+nx*(fr-1),'type','bhp','val',100*barsa,'comp_i',[0 1],'name','P');

% ---------------- simulate, record transfer response ----------------
dt=12*day; nstep=50;
schedule=simpleSchedule(dt*ones(nstep,1),'W',W);
[ws,states]=simulateScheduleAD(st,model,schedule);
% extract the LOCAL per-block transfer response at a column near the inlet:
% the fracture cell saturation drives the vertical matrix imbibition in that
% column (a resolved single matrix block) -- the level at which the closure applies.
i0=8; fcell=i0+(fr-1)*nx;                    % fracture cell (row fr) in column i0
mcol=i0+((1:ny)-1)*nx; mcol(fr)=[];         % matrix cells in that column
t=zeros(nstep,1); swf=zeros(nstep,1); swm=zeros(nstep,1);
for n=1:nstep
  t(n)=n*dt; swf(n)=states{n}.s(fcell,1); swm(n)=mean(states{n}.s(mcol,1));
end
fprintf('  simulation done: local column Swf=%.3f Swm=%.3f\n', swf(end), swm(end));

% ---------------- fit single-rate vs multirate to the INDEPENDENT truth ----------------
% matrix uptake y(t)=swm driven by fracture history u(t)=swf, via mode ODE.
u=swf; y=swm; tn=t/t(end);                 % normalized time
alpha=logspace(-0.5,2.5,30).';
% design matrix: response of each mode to history u (backward Euler), at times tn
Phi=zeros(nstep,numel(alpha));
for j=1:numel(alpha)
  m=0;
  for n=1:nstep
    if n==1, dtl=tn(1); uprev=u(1); else, dtl=tn(n)-tn(n-1); uprev=u(n); end
    m=(m+dtl*alpha(j)*uprev)/(1+dtl*alpha(j)); Phi(n,j)=m;
  end
end
% multirate: nonneg LS  y ~ Phi * w
w=lsqnonneg(Phi,y); ym=Phi*w;
R2m=1-sum((ym-y).^2)/sum((y-mean(y)).^2);
% single-rate: best single alpha (grid) with linear amplitude
as=logspace(-0.5,2.5,400); bestE=inf; jb=1;
for jj=1:numel(as)
  m=0; col=zeros(nstep,1);
  for n=1:nstep
    if n==1, dtl=tn(1); else, dtl=tn(n)-tn(n-1); end
    m=(m+dtl*as(jj)*u(n))/(1+dtl*as(jj)); col(n)=m;
  end
  a=(col'*y)/(col'*col); e=sum((a*col-y).^2);
  if e<bestE, bestE=e; jb=jj; ys=a*col; end
end
R2s=1-sum((ys-y).^2)/sum((y-mean(y)).^2);

fprintf('\n=== INDEPENDENT DFM REFERENCE: operator vs ground truth ===\n');
fprintf('resolved cells=%d, fracture cells=%d, final Swf=%.3f Swm=%.3f\n', G.cells.num, nnz(frac), swf(end), swm(end));
fprintf('R2 single-rate (Kazemi) = %.5f\n', R2s);
fprintf('R2 multirate operator    = %.5f\n', R2m);
fprintf('multirate error reduction vs single-rate = %.1fx\n', (1-R2s)/max(1-R2m,1e-9));

R.t=t; R.swf=swf; R.swm=swm; R.ym=ym; R.ys=ys; R.R2m=R2m; R.R2s=R2s;
save('-v7','results/res_dfm.mat','R');
fprintf('Saved: res_dfm.mat\n');
end
