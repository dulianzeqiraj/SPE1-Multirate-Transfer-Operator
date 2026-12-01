function out = imbBlock1D(P)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
%IMBBLOCK1D  Resolved countercurrent imbibition into a matrix slab of thickness
%   L whose two faces are fractures full of water at zero capillary pressure.
%
%   The slab is run until the dimensionless time tDmax, with geometric time
%   steps, and the uptake is normalized by capillary equilibrium:
%
%       rho(t) = (<Sw>(t) - Swc) / (Seq - Swc),
%
%   where Seq is the saturation at which the matrix capillary pressure is zero:
%   1 - Sor for a water-wet curve, less for a mixed-wet one. The time is made
%   dimensionless with the capillary time of the block,
%
%       t_c = phi (Seq - Swc) sqrt(mu_w mu_o) (L/2)^2 / (k Pe),
%
%   which is the scaling group of Mattax and Kyte (1962) and Ma et al. (1997)
%   written with the capillary pressure scale Pe in place of the interfacial
%   tension, the movable saturation Seq - Swc, and the characteristic length
%   L/2 of a slab open on two faces.
%
%   Fields of P, all optional, defaults in brackets:
%     L        slab thickness [m]                         [2]
%     k        permeability [mD]                          [1]
%     phi      porosity                                   [0.12]
%     muW,muO  viscosities [cP]                           [1, 5]
%     nW,nO    Corey exponents                            [2, 2]
%     Swc,Sor  end points                                 [0.1, 0.1]
%     Pe       capillary pressure at Swc [psi]            [50]
%     pcShape  'linear', 'power' (exponent pcExp) or
%              'mixed' (zero at normalized saturation
%              SeZero, negative beyond)                   ['linear']
%     pcExp    exponent of the 'power' shape              [3]
%     SeZero   zero crossing of the 'mixed' shape         [0.6]
%     Sb       water fraction offered at the faces        [1]
%     N        cells, clustered at the faces              [120]
%     tDmax    last dimensionless time                    [1000]
%     tD0      first dimensionless step                   [1e-5]
%     growth   ratio of successive steps                  [1.08]
%
%   Needs MRST with ad-core, ad-props and ad-blackoil loaded.

d = struct('L',2,'k',1,'phi',0.12,'muW',1,'muO',5,'nW',2,'nO',2,'Swc',0.1,'Sor',0.1, ...
           'Pe',50,'pcShape','linear','pcExp',3,'SeZero',0.6,'Sb',1,'N',120, ...
           'tDmax',1000,'tD0',1e-5,'growth',1.08);
if nargin < 1 || isempty(P), P = struct(); end
f = fieldnames(d);
for i = 1:numel(f)
  if ~isfield(P,f{i}) || isempty(P.(f{i})), P.(f{i}) = d.(f{i}); end
end

x = 0.5*P.L*(1 - cos(pi*(0:P.N)/P.N));          % nodes clustered at both faces
G = computeGeometry(tensorGrid(x, [0 1], [0 1]));
rock = makeRock(G, P.k*milli*darcy, P.phi);
[fluid, Seq] = blockFluid(P);
model = TwoPhaseOilWaterModel(G, rock, fluid);
model.gravity = [0 0 0];
model = model.validateModel();
st = initResSol(G, 100*barsa, [P.Swc, 1-P.Swc]);
st.wellSol = initWellSolAD([], model, st);
bc = pside([], G, 'xmin', 100*barsa, 'sat', [P.Sb, 1-P.Sb]);
bc = pside(bc, G, 'xmax', 100*barsa, 'sat', [P.Sb, 1-P.Sb]);

tc = P.phi*(Seq - P.Swc)*sqrt(P.muW*P.muO)*centi*poise*(P.L/2)^2/(P.k*milli*darcy*P.Pe*psia);
nstep = ceil(log(1 + P.tDmax*(P.growth-1)/P.tD0)/log(P.growth));
dt = P.tD0*tc*P.growth.^(0:nstep-1).';
solver = NonLinearSolver();
pv = poreVolume(G, rock);
t = cumsum(dt); R = zeros(nstep,1);
for k = 1:nstep
  st = solver.solveTimestep(st, dt(k), model, 'bc', bc);
  R(k) = sum(pv.*st.s(:,1))/sum(pv);
end
out = struct('t',t,'tD',t/tc,'R',R,'rho',(R-P.Swc)/(Seq-P.Swc),'Seq',Seq,'tc',tc, ...
             'tc_days',tc/day,'P',P,'x',G.cells.centroids(:,1),'SwEnd',st.s(:,1));
end
