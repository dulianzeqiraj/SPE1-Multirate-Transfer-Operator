function run_imb_truth()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% Ground truth: capillary imbibition resolved on a fine grid (MRST), for
% several matrix block sizes. Produces the true transfer response
% R(t)=<Sw>(t) against which the single-rate Kazemi closure and the
% multirate operator are measured.
% Make the package self-locating: resolve the package root from this file's
% own location, add the code folders to the path, and ensure the output
% folders exist, so the script runs from any current directory.
pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
if ~exist('figures','dir'), mkdir('figures'); end
MRST_ROOT = mrst_root();                 % locate MRST (see mrst_root.m)
run(fullfile(MRST_ROOT,'startup.m'));
mrstModule add ad-blackoil ad-core ad-props

Lblocks=[2 5 10];        % matrix block size (m)
N=100; Swi=0.1; Pe=50*psia;
res=struct('t',{},'R',{},'Lb',{});
for b=1:numel(Lblocks)
  Lb=Lblocks(b);
  G=computeGeometry(cartGrid([N,1,1],[Lb,1,1]*meter));
  rock=makeRock(G,1*milli*darcy,0.2);
  fluid=initSimpleADIFluid('phases','WO','mu',[1,3]*centi*poise,'rho',[1000,800],'n',[2,2]);
  fluid.pcOW=@(sw) Pe*(1-sw);
  model=TwoPhaseOilWaterModel(G,rock,fluid); model=model.validateModel();
  st=initResSol(G,100*barsa,[Swi,1-Swi]); st.wellSol=initWellSolAD([],model,st);
  bc=pside([],G,'xmin',100*barsa,'sat',[1,0]);
  bc=pside(bc,G,'xmax',100*barsa,'sat',[1,0]);
  solver=NonLinearSolver();
  nstep=60; dt=0.5*(Lb/2)^2*day;      % time scale ~ Lb^2 (capillary diffusion)
  t=zeros(nstep,1); R=zeros(nstep,1);
  for k=1:nstep
    st=solver.solveTimestep(st,dt,model,'bc',bc);
    t(k)=k*dt; R(k)=mean(st.s(:,1));
  end
  res(b).t=t; res(b).R=R; res(b).Lb=Lb;
  fprintf('Lb=%2d m: R(final)=%.4f, steps=%d, tmax=%.0f days\n', Lb, R(end), nstep, t(end)/day);
end
save('-v7','results/res_imb.mat','res');
fprintf('Saved: res_imb.mat\n');
end
