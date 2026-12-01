function run_ad_memory_validation()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% FULLY-IMPLICIT AD VALIDATION of the multirate memory transfer class.
% The learned multirate operator is deployed inside MRST's fully-implicit
% AD dual-porosity framework (MultirateMemoryTransferFunction carried by
% TwoPhaseOilWaterModelDPMemory) on the SAME field configuration as the
% sequential MINC solver of run_minc_field: 21x21 areal grid, 210x210 m,
% quarter-five-spot, identical Corey relative permeabilities, viscosities
% and learned spectrum. Both the multirate operator (J modes) and its
% single-rate limit (J=1, Kazemi-equivalent rate) are run fully implicitly
% and compared against the sequential MINC results in results/res_minc.mat.
%
% Requires: results/res_fit.mat (operator spectrum) and results/res_minc.mat
% (sequential reference). Set MRST_ROOT before running.
% Make the package self-locating: resolve the package root from this file's
% own location, add the code folders to the path, and ensure the output
% folders exist, so the script runs from any current directory.
pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
if ~exist('figures','dir'), mkdir('figures'); end
MRST_ROOT = mrst_root();
run(fullfile(MRST_ROOT,'startup.m'));
mrstModule add ad-blackoil ad-core ad-props dual-porosity

% ---------------- learned multirate spectrum (as in run_minc_field) ----------------
S=load('results/res_fit.mat'); O=S.O; st=O.store(2);
tauBlock=40*day;
alL=O.alpha; c=st.c; keep=c>1e-6;
alL=alL(keep)/tauBlock; bL=c(keep)/sum(c(keep));     % multirate spectrum [1/s]
aS=st.ab/tauBlock;                                    % single-rate equivalent [1/s]
fprintf('spectrum: J=%d modes, alpha in [%.2e, %.2e] 1/s; single-rate a=%.2e 1/s\n', ...
        numel(alL), min(alL), max(alL), aS);

% ---------------- field model (same as the sequential MINC port) ----------------
nx=21; ny=21;
G=computeGeometry(cartGrid([nx ny 1],[210 210 1]*meter));
rock_f=makeRock(G,400*milli*darcy,0.02);
rock_m=makeRock(G,1*milli*darcy,0.12);
Swc=0.1; Sor=0.1;
corey=@(s) (min(max((s-Swc)/(1-Swc-Sor),0),1)).^2;
fluid_f=initSimpleADIFluid('phases','WO','mu',[1 5]*centi*poise, ...
        'rho',[1000 800]*kilogram/meter^3,'c',[4e-10;1e-9]);   % 1/Pa (SI)
fluid_m=fluid_f;
fluid_f.krW=@(s) corey(s); fluid_f.krO=@(s) corey(s); fluid_f.krOW=@(s) corey(s);
fluid_m.krW=@(s) corey(s); fluid_m.krO=@(s) corey(s); fluid_m.krOW=@(s) corey(s);

pv_f=sum(poreVolume(G,rock_f)); pv_m=sum(poreVolume(G,rock_m));
OOIP=(pv_f+pv_m)*(1-Swc);
iInj=1; iProd=nx*ny;
Qinj=180*meter^3/day;
dt=2*day; nstep=60; schedule_dt=dt*ones(nstep,1);

% Kazemi-type pressure-equilibration coefficient (regularizes matrix pressure)
Lp=10; sigma_p=4*(1/Lp^2+1/Lp^2+1/Lp^2)*rock_m.perm(1,1);

ops={'MULTIRATE (AD fully implicit, J modes)','SINGLE-RATE (AD fully implicit, J=1)'};
OUT=struct('t',{},'qO',{},'qW',{},'wcut',{},'rec',{},'bt',{},'J',{});
for whichOp=1:2
  if whichOp==1, al=alL; bw=bL; else, al=aS; bw=1; end
  Jm=numel(al);
  model=TwoPhaseOilWaterModelDPMemory(G,{rock_f,rock_m},{fluid_f,fluid_m});
  model.transfer_model_object=MultirateMemoryTransferFunction(al,bw,sigma_p);
  model=model.validateModel();
  st0=initResSol(G,200*barsa,[Swc 1-Swc]);
  st0.wellSol=initWellSolAD([],model,st0);
  st0.pressure_matrix=st0.pressure; st0.sm=st0.s;
  st0.transfer_memory=repmat(Swc,G.cells.num,Jm);
  W=addWell([],G,rock_f,iInj,'type','rate','val',Qinj,'comp_i',[1 0],'name','INJ');
  W=addWell(W,G,rock_f,iProd,'type','bhp','val',100*barsa,'comp_i',[0 1],'name','PROD');
  sch=simpleSchedule(schedule_dt,'W',W);
  [ws,~]=simulateScheduleAD(st0,model,sch);
  qO=abs(cellfun(@(w) w(2).qOs, ws));            % m3/s
  qW=abs(cellfun(@(w) w(2).qWs, ws));
  t=cumsum(schedule_dt);
  wcut=qW./(qW+qO+1e-30);
  cumO=cumsum(qO.*schedule_dt);
  rec=cumO/OOIP;
  ib=find(wcut>0.1,1); bt=NaN; if ~isempty(ib), bt=t(ib)/day; end
  OUT(whichOp)=struct('t',t,'qO',qO,'qW',qW,'wcut',wcut,'rec',rec,'bt',bt,'J',Jm);
  fprintf('%s: breakthrough %.0f d, final wcut=%.3f, recovery=%.3f OOIP\n', ...
          ops{whichOp}, bt, wcut(end), rec(end));
end
dR=OUT(2).rec(end)-OUT(1).rec(end);
fprintf('\nAD fully implicit, multirate vs single-rate: recovery %.3f vs %.3f OOIP (diff %.1f%% OOIP)\n', ...
        OUT(1).rec(end), OUT(2).rec(end), 100*dR);

% ---------------- compare with the sequential MINC reference ----------------
M=load('results/res_minc.mat'); RM=M.R;
btMU=OUT(1).bt; btSR=OUT(2).bt;
ibM=find(RM.MU.wc>0.1,1); btMUseq=RM.MU.t(ibM)/day;
ibS=find(RM.SR.wc>0.1,1); btSRseq=RM.SR.t(ibS)/day;
fprintf('\n=== FULLY-IMPLICIT AD vs SEQUENTIAL MINC ===\n');
fprintf('%-28s %14s %14s\n','','AD implicit','sequential');
fprintf('%-28s %14.3f %14.3f\n','multirate recovery [OOIP]',OUT(1).rec(end),RM.MU.rec(end));
fprintf('%-28s %14.3f %14.3f\n','single-rate recovery [OOIP]',OUT(2).rec(end),RM.SR.rec(end));
fprintf('%-28s %14.1f %14.1f\n','multirate breakthrough [d]',btMU,btMUseq);
fprintf('%-28s %14.1f %14.1f\n','single-rate breakthrough [d]',btSR,btSRseq);
fprintf('%-28s %14.1f %14.1f\n','operator gap [%% OOIP]',100*dR,100*(RM.SR.rec(end)-RM.MU.rec(end)));

R.OUT=OUT; R.OOIP=OOIP; R.alL=alL; R.bL=bL; R.aS=aS; R.sigma_p=sigma_p;
save('-v7','results/res_ad_memory.mat','R');
fprintf('\nSaved: res_ad_memory.mat\n');
end
