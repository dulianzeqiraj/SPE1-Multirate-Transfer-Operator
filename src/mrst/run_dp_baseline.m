function run_dp_baseline()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% Classical dual-porosity (Warren-Root/Kazemi) baseline in MRST.
% Two-phase spontaneous water-oil imbibition: water flows quickly through
% the fractures and transfers into the matrix. Studies the sensitivity to
% the fracture spacing (matrix block size) through the Kazemi shape factor.
% This is the classical reference against which the learned operator is
% measured.
% Make the package self-locating: resolve the package root from this file's
% own location, add the code folders to the path, and ensure the output
% folders exist, so the script runs from any current directory.
pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
if ~exist('figures','dir'), mkdir('figures'); end
MRST_ROOT = mrst_root();                 % locate MRST (see mrst_root.m)
run(fullfile(MRST_ROOT,'startup.m'));
mrstModule add ad-blackoil ad-core ad-props dual-porosity

G=computeGeometry(cartGrid([50,1,1],[50,1,1]*meter));
rock_f=makeRock(G,100*milli*darcy,.01);
rock_m=makeRock(G,10*milli*darcy,.1);
pv_f=poreVolume(G,rock_f); pv_m=poreVolume(G,rock_m);

blocks=[2 5 10];          % fracture spacing L (m): [L L L]
labels={'L=2 m','L=5 m','L=10 m'};
nb=numel(blocks);
dt=5*day; nstep=70; tvec=(1:nstep)'*dt;
Swm=zeros(nstep,nb); Swf=zeros(nstep,nb); sigma=zeros(nb,1);

for b=1:nb
  L=blocks(b);
  fluid_f=initSimpleADIFluid('phases','WO','c',[1e-12;1e-12]);
  fluid_m=initSimpleADIFluid('phases','WO','c',[1e-12;1e-12]);
  fluid_m.pcOW=@(sw)100*psia;         % capillary pressure driving the imbibition
  model=TwoPhaseOilWaterModelDP(G,{rock_f,rock_m},{fluid_f,fluid_m});
  model.transfer_model_object=KazemiTwoPhaseTransferFunction('KazemiShapeFactor',[L,L,L]);
  sigma(b)=4*(1/L^2+1/L^2+1/L^2);      % Kazemi: sigma=4(1/lx^2+1/ly^2+1/lz^2)=12/L^2
  state=initResSol(G,0*psia,[0,1]); state.wellSol=initWellSolAD([],model,state);
  state.pressure_matrix=state.pressure; state.sm=state.s;
  bc=pside([],G,'xmax',0*psia,'sat',[1,0]); bc=pside(bc,G,'xmin',1000*psia,'sat',[1,0]);
  solver=NonLinearSolver(); model=model.validateModel();
  for k=1:nstep
    state=solver.solveTimestep(state,dt,model,'bc',bc);
    Swm(k,b)=sum(pv_m.*state.sm(:,1))/sum(pv_m);   % average matrix water saturation
    Swf(k,b)=sum(pv_f.*state.s(:,1))/sum(pv_f);     % average fracture water saturation
  end
  fprintf('%s: sigma=%.4f 1/m^2, Swm(final)=%.4f, Swf(final)=%.4f\n', labels{b}, sigma(b), Swm(end,b), Swf(end,b));
end

% transfer rate = d(Swm)/dt (proportional to the fracture-to-matrix flux)
Rate=zeros(nstep,nb);
for b=1:nb, Rate(:,b)=gradient(Swm(:,b),dt); end

% physical checks
mono=all(diff(Swm)>=-1e-8,1);           % monotonically increasing?
bounded=all(Swm(:)>=-1e-8 & Swm(:)<=1+1e-8);
fprintf('\nChecks: monotone imbibition (all 3 cases)=%d, saturations within [0,1]=%d\n', all(mono), bounded);
fprintf('Early-time transfer-rate ratio, L=2 vs L=10 m: %.1fx\n', Rate(3,1)/Rate(3,3));

R.tvec=tvec; R.Swm=Swm; R.Swf=Swf; R.Rate=Rate; R.blocks=blocks; R.labels={labels{:}}; R.sigma=sigma;
save('-v7','results/res_dp.mat','R');
fprintf('Saved: res_dp.mat\n');
end
