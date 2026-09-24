function run_ad_gap()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% WHERE THE 1.5 TO 1.9 PERCENT GAP BETWEEN THE TWO DEPLOYMENTS COMES FROM.
%
% The article reports that the fully implicit automatic-differentiation
% deployment gives 0.542 and 0.694 of the oil in place where the sequential MINC
% port gives 0.527 and 0.675, and attributes the residual to "the weak
% compressibility, the well model, and the implicit time discretization".
% Reviewer 1 replies that 1.5 to 1.9 percent of the oil in place is not
% negligible and needs more than an attribution. This script separates the three
% causes by turning them off one at a time:
%
%   dt              2, 1, 0.5 and 0.25 days over the same 120 day horizon
%   compressibility the reference values and a hundredfold smaller ones, which
%                   is the incompressible limit the sequential port assumes
%   well model      the bottomhole pressure of the producer, which the sequential
%                   port replaces by a pressure-controlled cell
%
% If the gap is a time-discretization artefact it shrinks under dt refinement; if
% it is compressibility it shrinks in the incompressible limit; if it is the well
% model it moves with the bottomhole pressure.

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
r = mrst_root(); run(fullfile(r,'startup.m'));
mrstModule add ad-blackoil ad-core ad-props dual-porosity

SEQ_MU = 0.52679; SEQ_SR = 0.67459; SEQ_GAP = 14.7799;   % the sequential reference

cases = { 'reference, dt 2 d',            struct()
          'dt 1 d',                       struct('dtDay',1)
          'dt 0.5 d',                     struct('dtDay',0.5)
          'dt 0.25 d',                    struct('dtDay',0.25)
          'compressibility / 100',        struct('cfac',0.01)
          'compressibility / 100, dt 0.5 d', struct('cfac',0.01,'dtDay',0.5)
          'producer bhp 50 bar',          struct('bhp',50)
          'producer bhp 150 bar',         struct('bhp',150) };

fprintf('%-34s %10s %10s %10s %10s %10s\n', ...
        'case','multirate','singlerate','gap %OOIP','d(mu) vs seq','d(gap)');
R = struct([]);
for i = 1:size(cases,1)
  P = defaults();
  f = fieldnames(cases{i,2});
  for k = 1:numel(f), P.(f{k}) = cases{i,2}.(f{k}); end
  o1 = adRun(P, 'multirate');
  o2 = adRun(P, 'singlerate');
  gap = 100*(o2.rec - o1.rec);
  fprintf('%-34s %10.5f %10.5f %10.4f %10.4f %10.4f\n', ...
          cases{i,1}, o1.rec, o2.rec, gap, o1.rec-SEQ_MU, gap-SEQ_GAP);
  R(i).name = cases{i,1}; R(i).mu = o1.rec; R(i).sr = o2.rec; R(i).gap = gap;
  R(i).btMU = o1.bt; R(i).btSR = o2.bt; R(i).P = P;
end

fprintf('\nsequential reference: multirate %.5f, single-rate %.5f, gap %.4f %%OOIP\n', ...
        SEQ_MU, SEQ_SR, SEQ_GAP);
d = [R.mu] - SEQ_MU;
fprintf('difference in the multirate recovery against the sequential port:\n');
fprintf('  at dt 2, 1, 0.5, 0.25 d : %.4f %.4f %.4f %.4f\n', d(1), d(2), d(3), d(4));
fprintf('  with compressibility reduced a hundredfold, dt 2 d : %.4f\n', d(5));
fprintf('  with both : %.4f\n', d(6));
fprintf('  with the producer at 50 and 150 bar : %.4f %.4f\n', d(7), d(8));

fprintf('\n=== BREAKTHROUGH AT EACH SETTING ===\n');
fprintf('%-34s %12s %12s\n','case','multirate [d]','single-rate [d]');
for i = 1:numel(R)
  fprintf('%-34s %12.2f %12.2f\n', R(i).name, R(i).btMU, R(i).btSR);
end

save('-v7','results/res_ad_gap.mat','R','SEQ_MU','SEQ_SR','SEQ_GAP');
fprintf('\nSaved: res_ad_gap.mat\n');
end

% ================================================================
function P = defaults()
P = struct('nx',21,'ny',21,'Lx',210,'Ly',210,'H',1,'kf',400,'km',1, ...
           'phif',0.02,'phim',0.12,'Qinj',180,'bhp',100,'dtDay',2, ...
           'Tday',120,'cfac',1,'tauBlockDay',40,'Lp',10,'p0',200);
end

function o = adRun(P, mode)
S = load('results/res_fit.mat'); O = S.O; st = O.store(2);
tauBlock = P.tauBlockDay*day;
alN = O.alpha; c = st.c; keep = c > 1e-6;
if strcmpi(mode,'multirate')
  al = alN(keep)/tauBlock; bw = c(keep)/sum(c(keep));
else
  al = st.ab/tauBlock; bw = 1;
end
Jm = numel(al);

G = computeGeometry(cartGrid([P.nx P.ny 1],[P.Lx P.Ly P.H]*meter));
rock_f = makeRock(G, P.kf*milli*darcy, P.phif);
rock_m = makeRock(G, P.km*milli*darcy, P.phim);
Swc = 0.1; Sor = 0.1;
corey = @(s) (min(max((s-Swc)/(1-Swc-Sor),0),1)).^2;
fluid_f = initSimpleADIFluid('phases','WO','mu',[1 5]*centi*poise, ...
          'rho',[1000 800]*kilogram/meter^3,'c',P.cfac*[4e-10;1e-9]);
fluid_m = fluid_f;
fluid_f.krW=@(s) corey(s); fluid_f.krO=@(s) corey(s); fluid_f.krOW=@(s) corey(s);
fluid_m.krW=@(s) corey(s); fluid_m.krO=@(s) corey(s); fluid_m.krOW=@(s) corey(s);

pv_f = sum(poreVolume(G,rock_f)); pv_m = sum(poreVolume(G,rock_m));
OOIP = (pv_f+pv_m)*(1-Swc);
iInj = 1; iProd = P.nx*P.ny;
sigma_p = 4*(3/P.Lp^2)*rock_m.perm(1,1);

model = TwoPhaseOilWaterModelDPMemory(G,{rock_f,rock_m},{fluid_f,fluid_m});
model.transfer_model_object = MultirateMemoryTransferFunction(al,bw,sigma_p);
model = model.validateModel();
st0 = initResSol(G, P.p0*barsa, [Swc 1-Swc]);
st0.wellSol = initWellSolAD([],model,st0);
st0.pressure_matrix = st0.pressure; st0.sm = st0.s;
st0.transfer_memory = repmat(Swc,G.cells.num,Jm);
W = addWell([],G,rock_f,iInj,'type','rate','val',P.Qinj*meter^3/day,'comp_i',[1 0],'name','INJ');
W = addWell(W,G,rock_f,iProd,'type','bhp','val',P.bhp*barsa,'comp_i',[0 1],'name','PROD');
nstep = round(P.Tday/P.dtDay);
sch = simpleSchedule(P.dtDay*day*ones(nstep,1),'W',W);
[ws,~] = simulateScheduleAD(st0, model, sch, 'Verbose', false);
qO = abs(cellfun(@(w) w(2).qOs, ws));
qW = abs(cellfun(@(w) w(2).qWs, ws));
dts = P.dtDay*day*ones(nstep,1);
t = cumsum(dts);
wcut = qW./(qW+qO+1e-30);
rec = cumsum(qO.*dts)/OOIP;
ib = find(wcut>0.1,1); bt = NaN; if ~isempty(ib), bt = t(ib)/day; end
o = struct('rec',rec(end),'bt',bt,'wcut',wcut(end),'OOIP',OOIP,'J',Jm);
end
