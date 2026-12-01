function out = dfmBand(P)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
%DFMBAND  Resolved waterflood along a fracture band embedded in matrix.
%
%   A two-dimensional domain of Lx by Ly with a horizontal band of fracture
%   cells, one cell thick, along the middle row. Water is injected at one end
%   of the band and fluid is produced at the other; the matrix above and below
%   imbibes from the band. No transfer function is assumed anywhere. The
%   output is the response of one resolved column: the saturation of its
%   fracture cell, u(t), and the mean saturation of its matrix cells, y(t),
%   both normalized between the end points.
%
%   The time steps grow geometrically from a small fraction of the capillary
%   time, so that the early response is resolved in time as well as in space.
%
%   Fields of P, defaults in brackets:
%     nx, ny   cells                                   [40 81]
%     Lx, Ly   domain [m]                              [40 4]
%     kf, phif fracture band [mD, -]                   [10000 0.5]
%     k, phi   matrix [mD, -]                          [2 0.10]
%     muW,muO  [cP]  [1 3]     nW,nO [2 2]    Swc,Sor [0.1 0.1]
%     Pe       matrix capillary scale [psi]            [100]
%     fracPc   'same' (the band has the matrix curve) or 'zero'
%     qinj     injection rate [m3/day]                 [0.5]
%     bhp      producer pressure [bar]                 [100]
%     tD0, growth, tDmax   first step, ratio of successive steps and last
%              time, in capillary times of the matrix  [1e-3 1.08 60]
%     col      column that is read                     [8]
%
%   The capillary time uses the matrix half-thickness on one side of the band.

d = struct('nx',40,'ny',81,'Lx',40,'Ly',4,'kf',10000,'phif',0.5,'k',2,'phi',0.10, ...
           'muW',1,'muO',3,'nW',2,'nO',2,'Swc',0.1,'Sor',0.1,'Pe',100,'pcShape','linear', ...
           'pcExp',3,'SeZero',0.6,'fracPc','same','qinj',0.5,'bhp',100, ...
           'tD0',1e-3,'growth',1.08,'tDmax',60,'col',8);
if nargin < 1 || isempty(P), P = struct(); end
f = fieldnames(d);
for i = 1:numel(f)
  if ~isfield(P,f{i}) || isempty(P.(f{i})), P.(f{i}) = d.(f{i}); end
end
nx = P.nx; ny = P.ny; fr = (ny+1)/2;
G = computeGeometry(cartGrid([nx ny],[P.Lx P.Ly]*meter));
nc = G.cells.num;
row = ceil((1:nc).'/nx); frac = (row == fr);
k = P.k*milli*darcy*ones(nc,1); poro = P.phi*ones(nc,1);
k(frac) = P.kf*milli*darcy; poro(frac) = P.phif;
rock = makeRock(G, k, poro);
peCell = ones(nc,1);
if strcmpi(P.fracPc,'zero'), peCell(frac) = 0; end
fluid = blockFluid(P, peCell);
model = TwoPhaseOilWaterModel(G, rock, fluid);
model.gravity = [0 0 0];
model = model.validateModel();
st = initResSol(G, P.bhp*barsa, [P.Swc 1-P.Swc]);
W = addWell([], G, rock, 1+nx*(fr-1), 'type','rate','val',P.qinj*meter^3/day,'comp_i',[1 0],'name','I');
W = addWell(W, G, rock, nx+nx*(fr-1), 'type','bhp','val',P.bhp*barsa,'comp_i',[0 1],'name','P');
st.wellSol = initWellSolAD(W, model, st);

den = 1 - P.Swc - P.Sor;
hm = 0.5*(P.Ly - P.Ly/ny);                      % matrix thickness on one side of the band
tc = P.phi*den*sqrt(P.muW*P.muO)*centi*poise*hm^2/(P.k*milli*darcy*P.Pe*psia);
nstep = ceil(log(1 + P.tDmax*(P.growth-1)/P.tD0)/log(P.growth));
dt = P.tD0*tc*P.growth.^(0:nstep-1).';
solver = NonLinearSolver('maxIterations', 20, 'maxTimestepCuts', 12);
fcell = P.col + (fr-1)*nx;
mcol = P.col + ((1:ny)-1)*nx; mcol(fr) = [];
pv = poreVolume(G, rock);
t = cumsum(dt); u = zeros(nstep,1); y = zeros(nstep,1);
for n = 1:nstep
  st = solver.solveTimestep(st, dt(n), model, 'W', W);
  s = st.s(:,1);
  u(n) = (s(fcell) - P.Swc)/den;
  y(n) = (sum(pv(mcol).*s(mcol))/sum(pv(mcol)) - P.Swc)/den;
end
out = struct('t',t,'tD',t/tc,'u',u,'rho',y,'tc',tc,'tc_days',tc/day,'hm',hm,'P',P, ...
             'bandPV',sum(pv(frac)),'matrixPV',sum(pv(~frac)));
end
