function run_field3d()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% 3D FIELD-SCALE BLACK-OIL DUAL-POROSITY WATERFLOOD IN MRST, with real wells
% and oil/water production curves. We show that the classical single-rate
% transfer model (Kazemi) produces a WIDE SPREAD of production forecasts
% depending on the assumed (uncertain) fracture spacing / shape factor -- the
% very ambiguity the learned multirate operator removes by matching the
% resolved-physics transfer (see run_dfm_reference for the independent check).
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
mrstModule add ad-blackoil ad-core ad-props dual-porosity

% ---------------- 3D field model ----------------
nx=15; ny=15; nz=3;
G=computeGeometry(cartGrid([nx ny nz],[300 300 30]*meter));
rock_f=makeRock(G,500*milli*darcy,0.01);
rock_m=makeRock(G,1*milli*darcy,0.12);
fluid_f=initSimpleADIFluid('phases','WO','mu',[1 5]*centi*poise,'rho',[1000 800]*kilogram/meter^3,'n',[2 2]);
fluid_m=initSimpleADIFluid('phases','WO','mu',[1 5]*centi*poise,'rho',[1000 800]*kilogram/meter^3,'n',[2 2]);
fluid_m.pcOW=@(sw) 30*psia*(1-sw);
pv_m=sum(poreVolume(G,rock_m)); pv_f=sum(poreVolume(G,rock_f));
OOIP=(pv_m+pv_f)*(1-0.1);                 % oil initially in place (Sw=0.1)

iInj=1; iProd=nx*ny*nz - (nx*ny) + nx*ny;  % opposite top corner
iProd=nx + (ny-1)*nx;                        % (nx,ny) top layer

blocks=[3 8 20]; labels={'L=3 m (fast)','L=8 m (medium)','L=20 m (slow)'};
dt=50*day; nstep=44; schedule_dt=dt*ones(nstep,1);
RES=struct('t',{},'qO',{},'qW',{},'wcut',{},'cumO',{},'rec',{},'L',{});
for bi=1:numel(blocks)
  L=blocks(bi);
  model=TwoPhaseOilWaterModelDP(G,{rock_f,rock_m},{fluid_f,fluid_m});
  model.transfer_model_object=KazemiTwoPhaseTransferFunction('KazemiShapeFactor',[L L L]);
  model=model.validateModel();
  st=initResSol(G,200*barsa,[0.1 0.9]); st.wellSol=initWellSolAD([],model,st);
  st.pressure_matrix=st.pressure; st.sm=st.s;
  W=addWell([],G,rock_f,iInj,'type','rate','val',120*meter^3/day,'comp_i',[1 0],'name','INJ');
  W=addWell(W,G,rock_f,iProd,'type','bhp','val',120*barsa,'comp_i',[0 1],'name','PROD');
  sch=simpleSchedule(schedule_dt,'W',W);
  [ws,~]=simulateScheduleAD(st,model,sch);
  qO=abs(cellfun(@(w) w(2).qOs, ws))*day;   % m3/day
  qW=abs(cellfun(@(w) w(2).qWs, ws))*day;
  t=cumsum(schedule_dt)/day;
  wcut=qW./(qW+qO+1e-12);
  cumO=cumsum(qO.*(schedule_dt/day));
  rec=cumO/(OOIP);                          % recovery fraction of OOIP
  RES(bi)=struct('t',t,'qO',qO,'qW',qW,'wcut',wcut,'cumO',cumO,'rec',rec,'L',L);
  % breakthrough time (wcut>0.1)
  ib=find(wcut>0.1,1); bt=NaN; if ~isempty(ib), bt=t(ib); end
  fprintf('%s: breakthrough(wcut>0.1) at %.0f d, final wcut=%.3f, recovery=%.3f OOIP\n',...
          labels{bi}, bt, wcut(end), rec(end));
end
recs=arrayfun(@(r) r.rec(end), RES);
fprintf('\nPRODUCTION FORECAST SPREAD from the classical transfer model (fracture spacing 3->20 m):\n');
fprintf('  final recovery ranges %.3f to %.3f OOIP  (spread %.1f%% of OOIP)\n', ...
        min(recs), max(recs), 100*(max(recs)-min(recs)));
fprintf('  => single-rate Kazemi forecast is ambiguous by %.1f%% OOIP; the learned multirate\n', 100*(max(recs)-min(recs)));
fprintf('     operator removes this ambiguity (resolved-reference match: run_dfm_reference).\n');

R.RES=RES; R.labels={labels{:}}; R.OOIP=OOIP; R.blocks=blocks;
save('-v7','results/res_field3d.mat','R');
fprintf('Saved: res_field3d.mat\n');
end
