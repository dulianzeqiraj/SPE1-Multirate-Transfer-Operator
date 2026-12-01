function out = sectorFI(P)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
%SECTORFI  One fully implicit dual-porosity run of the three-dimensional sector,
%   with the closure of choice and, optionally, coupled to linear poroelasticity.
%
%   The sector is a box of 300 x 300 x 30 m with a vertical injector and a
%   vertical producer in opposite corners. The fracture continuum carries the
%   flow; the matrix exchanges with it through one of
%
%     'multirate'   the calibrated spectrum (MultirateMemoryTransferFunction)
%     'singlerate'  the best single rate on the same calibration curve
%     'kazemi'      the Kazemi transfer of the MRST dual-porosity module, with
%                   the geometric shape factor of the spacing and the matrix
%                   capillary pressure of the calibration rock. P.shape sets
%                   the block: 'slab', one fracture set, 4 k_m/L^2, which is
%                   the geometry the kernel was calibrated on, or 'cube',
%                   three sets, 12 k_m/L^2
%
%   The spacing L and a multiplier on the fracture permeability may be given
%   per cell, which is how heterogeneity enters.
%
%   GEOMECHANICS (P.mech.mode)
%     'none'        no stress dependence
%     'coupled'     fixed-stress split: within each time step the flow problem
%                   is solved with the fixed-stress storage, the displacement
%                   is solved by the virtual element method with the new
%                   matrix pressure, and the two are iterated until the
%                   pressure stops changing
%     'monolithic'  the displacement is eliminated and the same discrete
%                   system is solved in one Newton loop; the reference for the
%                   split
%   The effective normal stress on a vertical fracture set normal to x,
%   sigN = sig0 - (C:eps)_xx, sets the aperture ratio by the Barton-Bandis law,
%   the fracture permeability by the cubic law, the fracture pore volume in the
%   ratio of the aperture, and the transfer rates by exp(-gc (sigN - sig0)).
%   The given kf, phif and rates are those of the initial state. Which of the
%   three follow the stress is set by P.mech.use = [kf phif rates], so that the
%   effects can be isolated; with propsLag true they are updated once per time
%   step, with false inside the iteration.
%
%   Fields of P, all optional, defaults in brackets:
%     nx,ny,nz [20 20 4]   Lx,Ly,Lz [300 300 30] m
%     kf [500] mD   phif [0.01]   km [1] mD   phim [0.12]
%     L [3] m, scalar or one value per cell     kfMult [], one value per cell
%     closure ['multirate']    kappa [1] calibration factor on the rates
%     Qinj [120] m3/day   bhp [120] bar   p0 [200] bar
%     Tday [2200]   dtDay [25]
%     cW [4e-10], cO [1e-9] 1/Pa   muW [1], muO [5] cP   Swc, Sor [0.1]
%     PeMat [50] psi, matrix capillary scale of the Kazemi closure
%     sigmaPfac [1] multiplier on the pressure-exchange coefficient 12 km/L^2
%     tolCNV, tolMB  convergence tolerances of the Newton iteration; empty
%                   keeps those of the module (1e-3 and none)
%     forcing ['target'] or 'supply', s0 [0.1]: how the fracture saturation
%                   drives the kernel (see MultirateMemoryTransferFunction)
%     gravity [true]
%     mech  struct with mode ['none'], sig0 [10] MPa, E [10e9] Pa, nu [0.25],
%           alphaB [0.8], b0 [200] um, Kni [0.08] MPa/um, vmRatio [0.75],
%           gc [0.03] 1/MPa, tol [1e-6], maxIt [40], propsLag [true],
%           use [true true true]
%
%   Needs MRST with ad-core, ad-props, ad-blackoil, dual-porosity and, for the
%   geomechanics, vemmech and ad-mechanics.

d = struct('nx',20,'ny',20,'nz',4,'Lx',300,'Ly',300,'Lz',30,'kf',500,'phif',0.01, ...
           'km',1,'phim',0.12,'L',3,'kfMult',[],'closure','multirate','kappa',1, ...
           'Qinj',120,'bhp',120,'p0',200,'Tday',2200,'dtDay',25,'cW',4e-10,'cO',1e-9, ...
           'muW',1,'muO',5,'Swc',0.1,'Sor',0.1,'PeMat',50,'sigmaPfac',1,'gravity',true, ...
           'mech',[],'quiet',true,'keepStates',false,'shape','cube','tolCNV',[],'tolMB',[],'forcing','target','s0',0.1);
if nargin < 1 || isempty(P), P = struct(); end
f = fieldnames(d);
for i = 1:numel(f)
  if ~isfield(P,f{i}) || (isempty(P.(f{i})) && ~isempty(d.(f{i}))), P.(f{i}) = d.(f{i}); end
end
dm = struct('mode','none','sig0',10,'E',10e9,'nu',0.25,'alphaB',0.8,'b0',200,'Kni',0.08, ...
            'vmRatio',0.75,'gc',0.03,'tol',1e-6,'maxIt',40,'propsLag',true,'use',[true true true]);
if isempty(P.mech), P.mech = struct(); end
f = fieldnames(dm);
for i = 1:numel(f)
  if ~isfield(P.mech,f{i}) || isempty(P.mech.(f{i})), P.mech.(f{i}) = dm.(f{i}); end
end
M = P.mech; coupled = ~strcmpi(M.mode,'none');
tStart = tic;

% ---------------- grid, rock, fluids ----------------
G = computeGeometry(cartGrid([P.nx P.ny P.nz],[P.Lx P.Ly P.Lz]*meter));
nc = G.cells.num; V = G.cells.volumes;
Lc = P.L(:).*ones(nc,1);
if isempty(P.kfMult), kfM = ones(nc,1); else, kfM = P.kfMult(:); end
rock_f = makeRock(G, P.kf*milli*darcy.*kfM, P.phif);
rock_m = makeRock(G, P.km*milli*darcy, P.phim);
Swc = P.Swc; Sor = P.Sor; den = 1 - Swc - Sor;
Se = @(s) min(max((s - Swc)/den, 0), 1);
p0 = P.p0*barsa;
fluid_f = initSimpleADIFluid('phases','WO','mu',[P.muW P.muO]*centi*poise, ...
          'rho',[1000 800]*kilogram/meter^3,'c',[P.cW; P.cO],'pRef',p0);
fluid_f.krW  = @(s) Se(s).^2;
fluid_f.krO  = @(so) (min(max((so - Sor)/den, 0), 1)).^2;
fluid_f.krOW = fluid_f.krO;
fluid_m = fluid_f;

model = TwoPhaseOilWaterModelDPMemory(G, {rock_f, rock_m}, {fluid_f, fluid_m});
if ~P.gravity, model.gravity = [0 0 0]; end
memory = false; J = 0; rate0 = [];
switch lower(P.closure)
  case 'kazemi'
    model.fluid_matrix.pcOW = @(s) P.PeMat*psia*(1 - Se(s));
    if strcmpi(P.shape,'slab'), dims = [Lc, inf(nc,2)]; else, dims = [Lc Lc Lc]; end
    model.transfer_model_object = KazemiTwoPhaseTransferFunction('KazemiShapeFactor', dims);
  case {'multirate','singlerate'}
    spec = loadSpectrum();
    if strcmpi(P.closure,'multirate'), alN = spec.alN; bw = spec.b; else, alN = spec.ab; bw = 1; end
    rate0 = P.kappa./(spec.tcCoef*Lc.^2*day);                 % 1/t_c per cell [1/s]
    sigp = P.sigmaPfac*12./Lc.^2.*rock_m.perm(:,1);
    tfm = MultirateMemoryTransferFunction(alN, bw, rate0, sigp);
    tfm.forcing = P.forcing; tfm.s0 = P.s0; tfm.Swc = Swc; tfm.Sor = Sor;
    model.transfer_model_object = tfm;
    memory = true; J = numel(alN);
  otherwise
    error('sectorFI: unknown closure %s', P.closure);
end
model = model.validateModel();
if ~isempty(P.tolCNV), model.toleranceCNV = P.tolCNV; end
if ~isempty(P.tolMB),  model.toleranceMB  = P.tolMB;  end

% ---------------- initial state, wells, schedule ----------------
st = initResSol(G, p0, [Swc 1-Swc]);
if P.gravity
  z = G.cells.centroids(:,3);
  st.pressure = p0 + 800*norm(gravity)*(z - mean(z));
end
st.pressure_matrix = st.pressure; st.sm = st.s;
if memory, st.transfer_memory = repmat(Swc, nc, J); end
W = verticalWell([], G, rock_f, 1, 1, [], 'type','rate','val',P.Qinj*meter^3/day, ...
                 'comp_i',[1 0],'name','INJ','radius',0.1);
W = verticalWell(W, G, rock_f, P.nx, P.ny, [], 'type','bhp','val',P.bhp*barsa, ...
                 'comp_i',[0 1],'name','PROD','radius',0.1);
st.wellSol = initWellSolAD(W, model, st);
W0 = W;
nstep = round(P.Tday/P.dtDay);
dts = P.dtDay*day*ones(nstep,1);
ramp = P.dtDay*day*[0.02 0.03 0.05 0.1 0.2 0.25 0.35].';       % sums to one step
dts = [ramp; dts(2:end)];
nstep = numel(dts);

pvf0 = poreVolume(G, rock_f); pvm0 = poreVolume(G, rock_m);
bW = @(p) fluid_f.bW(p); bO = @(p) fluid_f.bO(p);
OOIP = sum(pvf0.*bO(st.pressure).*(1-Swc)) + sum(pvm0.*bO(st.pressure).*(1-Swc));
PV0 = sum(pvf0) + sum(pvm0);

% ---------------- geomechanics ----------------
if coupled
  mrstModule add vemmech ad-mechanics
  Gm = createAugmentedGrid(G);
  C = Enu2C(M.E*ones(nc,1), M.nu*ones(nc,1), Gm);
  X = Gm.nodes.coords; tolx = 1e-8;
  onX = find(abs(X(:,1)) < tolx | abs(X(:,1) - P.Lx) < tolx);
  onY = find(abs(X(:,2)) < tolx | abs(X(:,2) - P.Ly) < tolx);
  onB = find(abs(X(:,3) - P.Lz) < tolx);
  bcn = [onX; onY; onB];
  msk = [repmat([1 0 0], numel(onX), 1); repmat([0 1 0], numel(onY), 1); repmat([0 0 1], numel(onB), 1)];
  el_bc = struct('disp_bc', struct('nodes', bcn, 'uu', zeros(numel(bcn),3), 'mask', msk), 'force_bc', []);
  ops = setupOperatorsVEM(Gm, C, el_bc, @(x) 0*x, 1, []);
  dA = decomposition(ops.A, 'chol');
  Kdr = M.E/(3*(1 - 2*M.nu));
  invN = (M.alphaB - (P.phif + P.phim))*(1 - M.alphaB)/Kdr;
  betaV = V*(M.alphaB^2/Kdr + invN);
  Sstar = M.Kni*M.b0;                                   % closure stress [MPa]
  apr = @(s) 1 - s./(Sstar + s/M.vmRatio);              % aperture ratio at stress s [MPa]
  mechSolve = @(pm) mechStep(dA, ops, M.alphaB, pm - st.pressure_matrix, V);
  epsN = zeros(nc,1); sigN = M.sig0*ones(nc,1);
  pvfN = pvf0; pvmN = pvm0;                             % pore volumes at time n
  if strcmpi(M.mode,'monolithic')
    Emap = (ops.div*(dA\full(ops.gradP*M.alphaB)))./V;  % pressure change -> volumetric strain
    Emap = sparse(Emap);
  end
end

% ---------------- time loop ----------------
solver = NonLinearSolver('maxIterations', 25);
t = cumsum(dts); qO = zeros(nstep,1); qW = zeros(nstep,1); qInj = zeros(nstep,1);
newt = zeros(nstep,1); fsIts = zeros(nstep,1); fsRate = nan(nstep,1); fsErr = cell(nstep,1);
pAvg = zeros(nstep,1); sigStat = nan(nstep,3); mbW = zeros(nstep,1); dpfm = zeros(nstep,1);
Wtot0 = waterInPlace(st, pvf0, pvm0, bW); Otot0 = oilInPlace(st, pvf0, pvm0, bO);
cumWin = 0; cumWout = 0; cumOout = 0; mbO = zeros(nstep,1);
if P.keepStates, states = cell(nstep,1); end
pvfUse = pvf0; pvmUse = pvm0;
for n = 1:nstep
  dt = dts(n);
  if ~coupled
    [stNew, rep] = solver.solveTimestep(st, dt, model, 'W', W);
    newt(n) = rep.Iterations;
  else
    % properties that follow the stress, evaluated at the stress of time n
    [pvfNew, model, W] = applyStress(model, W, W0, G, rock_f, pvf0, rate0, sigN, M, apr);
    gm = struct('mode','fixedstress','pvfNew',pvfNew,'pvfOld',pvfN,'pvmOld',pvmN, ...
                'betaV',betaV,'deltaV',zeros(nc,1),'pmOld',st.pressure_matrix);
    if strcmpi(M.mode,'monolithic')
      gm.mode = 'monolithic'; gm.E = Emap; gm.pInit = pvm0*0 + initialPm(P, G, p0);
      gm.epsOld = epsN; gm.alphaV = V*M.alphaB; gm.invNV = V*invN;
      model.geomech = gm;
      [stNew, rep] = solver.solveTimestep(st, dt, model, 'W', W);
      newt(n) = rep.Iterations;
      [epsK, sigK] = mechSolve(stNew.pressure_matrix); sigK = M.sig0 - sigK;
      pvmUse = pvmN + gm.alphaV.*(epsK - epsN) + gm.invNV.*(stNew.pressure_matrix - st.pressure_matrix) ...
               - (pvfNew - pvfN);
    else
      guess = st; pmPrev = st.pressure_matrix; errs = zeros(M.maxIt,1);
      for it = 1:M.maxIt
        model.geomech = gm;
        [stK, rep] = solver.solveTimestep(st, dt, model, 'W', W, 'initialGuess', guess);
        newt(n) = newt(n) + rep.Iterations;
        pmK = stK.pressure_matrix;
        [epsK, sigK] = mechSolve(pmK); sigK = M.sig0 - sigK;
        errs(it) = max(abs(pmK - pmPrev));
        scale = max(max(abs(pmK - st.pressure_matrix)), 1e3);
        pvmUse = pvmN + betaV.*(pmK - st.pressure_matrix) + gm.deltaV - (gm.pvfNew - pvfN);
        done = it > 1 && errs(it) < M.tol*scale;
        if done, break; end
        gm.deltaV = V.*(M.alphaB*(epsK - epsN) - (M.alphaB^2/Kdr)*(pmK - st.pressure_matrix));
        if ~M.propsLag
          [gm.pvfNew, model, W] = applyStress(model, W, W0, G, rock_f, pvf0, rate0, sigK, M, apr);
        end
        pmPrev = pmK; guess = stK;
      end
      stNew = stK; pvfNew = gm.pvfNew;
      fsIts(n) = it; fsErr{n} = errs(1:it);
      if it >= 4, e = errs(2:it); fsRate(n) = exp(mean(diff(log(e(e > 0))))); end
    end
    epsN = epsK; sigN = sigK; pvfN = pvfNew; pvmN = pvmUse; pvfUse = pvfNew;
    sigStat(n,:) = [mean(sigN) min(sigN) max(sigN)];
  end
  st = stNew;
  ws = st.wellSol;
  qInj(n) = ws(1).qWs; qO(n) = -ws(2).qOs; qW(n) = -ws(2).qWs;
  cumWin = cumWin + qInj(n)*dt; cumWout = cumWout + qW(n)*dt;
  pAvg(n) = sum((pvfUse + pvmUse).*st.pressure_matrix)/sum(pvfUse + pvmUse);
  mbW(n) = (waterInPlace(st, pvfUse, pvmUse, bW) - Wtot0 - (cumWin - cumWout))/PV0;
  cumOout = cumOout + qO(n)*dt;
  mbO(n) = (oilInPlace(st, pvfUse, pvmUse, bO) - Otot0 + cumOout)/PV0;
  dpfm(n) = max(abs(st.pressure - st.pressure_matrix));
  if P.keepStates, states{n} = st; end
end
wcut = qW./(qW + qO + 1e-30);
rec = cumsum(qO.*dts)/OOIP;
ib = find(wcut > 0.1, 1); bt = NaN; if ~isempty(ib), bt = t(ib)/day; end
out = struct('t',t/day,'qO',qO*day,'qW',qW*day,'qInj',qInj*day,'wcut',wcut,'rec',rec, ...
             'recovery',rec(end),'bt_days',bt,'OOIP',OOIP,'PV0',PV0,'pAvg',pAvg/barsa, ...
             'newton',newt,'mbWater',mbW,'mbMax',max(abs(mbW)),'mbOil',mbO,'mbOilMax',max(abs(mbO)),'nc',nc,'J',J, ...
             'time',toc(tStart),'PVI',cumWin/PV0,'dpfm',max(dpfm)/barsa);
if memory
  out.memGap = max(abs(st.sm(:,1) - st.transfer_memory*model.transfer_model_object.b(:)));
end
if coupled
  out.fsIts = fsIts; out.fsRate = fsRate; out.fsErr = fsErr; out.sigStat = sigStat;
  out.sigN = sigN; out.aperRatio = apr(sigN)./apr(M.sig0); out.epsV = epsN;
end
out.pm = st.pressure_matrix/barsa; out.swf = st.s(:,1); out.swm = st.sm(:,1);
if P.keepStates, out.states = states; end
if ~P.quiet
  fprintf('%-10s mech %-10s recovery %.5f bt %.0f d, pAvg end %.1f bar, water balance %.1e, %d Newton, %.0f s\n', ...
          P.closure, M.mode, rec(end), bt, out.pAvg(end), out.mbMax, sum(newt), out.time);
end
end

% ---------------------------------------------------------------- helpers
function pm0 = initialPm(P, G, p0)
pm0 = p0*ones(G.cells.num,1);
if P.gravity
  z = G.cells.centroids(:,3);
  pm0 = p0 + 800*norm(gravity)*(z - mean(z));
end
end

function Wt = waterInPlace(st, pvf, pvm, bW)
Wt = sum(pvf.*bW(st.pressure).*st.s(:,1)) + sum(pvm.*bW(st.pressure_matrix).*st.sm(:,1));
end

function Ot = oilInPlace(st, pvf, pvm, bO)
Ot = sum(pvf.*bO(st.pressure).*(1 - st.s(:,1))) + sum(pvm.*bO(st.pressure_matrix).*(1 - st.sm(:,1)));
end

function [epsV, sxx] = mechStep(dA, ops, alphaB, dp, V)
% displacement increment for the matrix-pressure change dp, its volumetric
% strain and the xx component of the effective stress change [MPa], tension
% positive
x = dA\(ops.gradP*(alphaB*dp));
epsV = (ops.div*x)./V;
s = reshape(ops.stress*x, 6, []).';
sxx = s(:,1)/1e6;
end

function [pvf, model, W] = applyStress(model, W, W0, G, rock_f, pvf0, rate0, sigN, M, apr)
% fracture permeability, fracture pore volume and transfer rates at the
% effective normal stress sigN [MPa], relative to the initial state sig0
rr = apr(sigN)./apr(M.sig0);
pvf = pvf0;
if M.use(1)
  rk = rock_f; rk.perm = rock_f.perm.*rr.^3;
  T = getFaceTransmissibility(G, rk);
  model.operators.T_all = T; model.operators.T = T(model.operators.internalConn);
  for i = 1:numel(W), W(i).WI = W0(i).WI.*rr(W(i).cells).^3; end
end
if M.use(2), pvf = pvf0.*rr; end
tf = model.transfer_model_object;
if M.use(3) && isa(tf, 'MultirateMemoryTransferFunction')
  tf.rateScale = rate0.*exp(-M.gc*(sigN - M.sig0));
  model.transfer_model_object = tf;
end
end
