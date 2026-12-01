function out = imbBlock2D(P)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
%IMBBLOCK2D  Resolved imbibition into a two-dimensional matrix block.
%
%   mode 'square'  a block of side L with all four faces on water-filled
%                  fractures, modelled as one quarter by symmetry. It tests
%                  the characteristic length: L_c^2 = V / sum(A_i/l_i) = L^2/8.
%   mode 'level'   a block of thickness L and height H between two vertical
%                  fractures in which the water level rises from the base, the
%                  level being a prescribed function of time. Modelled as the
%                  half block next to one fracture. The fracture face is at
%                  the fracture pressure with zero capillary pressure; below
%                  the level it offers water, above it oil. It tests the
%                  convolution of the kernel with the fracture saturation,
%                  which here is the immersed fraction level/H.
%
%   Rock and fluid fields as in imbBlock1D. Further fields:
%     H        block height of the 'level' mode [m]            [4]
%     level    function handle, tD -> immersed fraction in [0,1]
%     dry      what the fracture face offers above the water level:
%              'oil'    oil at the fracture pressure, so that the oil displaced
%                       below the level may also leave through the dry part of
%                       the face (cocurrent flow is allowed)            ['oil']
%              'closed' nothing, so that the oil leaves through the wetted
%                       part only (countercurrent flow), which is the
%                       condition of the calibration run
%     tDcap    function handle, tD -> largest allowed step, or []
%     nx, nz   cells across the half thickness and along the height [30 40]
%     tDmax    last dimensionless time                          [300]
%
%   The dimensionless time uses the capillary time of the slab, with L/2.

d = struct('L',2,'k',1,'phi',0.12,'muW',1,'muO',5,'nW',2,'nO',2,'Swc',0.1,'Sor',0.1, ...
           'Pe',50,'pcShape','linear','pcExp',3,'SeZero',0.6,'mode','level','H',4, ...
           'level',@(tD) min(tD/3,1),'dry','oil','tDcap',[],'nx',30,'nz',40,'tDmax',300, ...
           'tD0',1e-4,'growth',1.1);
if nargin < 1 || isempty(P), P = struct(); end
f = fieldnames(d);
for i = 1:numel(f)
  if ~isfield(P,f{i}) || (isempty(P.(f{i})) && ~isempty(d.(f{i}))), P.(f{i}) = d.(f{i}); end
end
a = P.L/2;
xg = a*((0:P.nx)/P.nx).^1.8;                    % clustered at the fracture face x = 0
if strcmpi(P.mode,'square')
  zg = xg; P.nz = P.nx;
else
  zg = linspace(0, P.H, P.nz+1);
end
G = computeGeometry(tensorGrid(xg, [0 1], zg));
rock = makeRock(G, P.k*milli*darcy, P.phi);
[fluid, Seq] = blockFluid(P);
model = TwoPhaseOilWaterModel(G, rock, fluid);
model.gravity = [0 0 0];
model = model.validateModel();
st = initResSol(G, 100*barsa, [P.Swc, 1-P.Swc]);
st.wellSol = initWellSolAD([], model, st);

bf = boundaryFaces(G); fc = G.faces.centroids(bf,:);
fx = bf(abs(fc(:,1)) < 1e-10);                  % fracture face at x = 0
[~, o] = sort(G.faces.centroids(fx,3)); fx = fx(o);
fz = bf(abs(fc(:,3)) < 1e-10);                  % face at z = 0 (second fracture, 'square')
zlo = zg(1:end-1).'; zhi = zg(2:end).';

tc = P.phi*(Seq - P.Swc)*sqrt(P.muW*P.muO)*centi*poise*a^2/(P.k*milli*darcy*P.Pe*psia);
solver = NonLinearSolver('maxIterations', 20, 'maxTimestepCuts', 14);
pv = poreVolume(G, rock);
tD = 0; t = []; u = []; y = []; dtD = P.tD0;
while tD < P.tDmax
  if ~isempty(P.tDcap), dtD = min(dtD, P.tDcap(tD)); end
  tDn = tD + dtD;
  if strcmpi(P.mode,'square')
    bc = addBC([], [fx; fz], 'pressure', 100*barsa, 'sat', [1 0]);
    lev = 1;
  else
    lev = P.level(tDn);
    wet = min(max((lev*P.H - zlo)./(zhi - zlo), 0), 1);     % wetted fraction of each face
    if strcmpi(P.dry,'closed')
      on = wet > 0;                                         % faces the water has reached
      bc = addBC([], fx(on), 'pressure', 100*barsa, 'sat', [ones(nnz(on),1), zeros(nnz(on),1)]);
    else
      bc = addBC([], fx, 'pressure', 100*barsa, 'sat', [wet, 1-wet]);
    end
  end
  st = solver.solveTimestep(st, dtD*tc, model, 'bc', bc);
  tD = tDn; dtD = dtD*P.growth;
  t(end+1,1) = tD*tc; u(end+1,1) = lev; %#ok<AGROW>
  y(end+1,1) = (sum(pv.*st.s(:,1))/sum(pv) - P.Swc)/(Seq - P.Swc); %#ok<AGROW>
end
out = struct('t',t,'tD',t/tc,'u',u,'rho',y,'tc',tc,'tc_days',tc/day,'Seq',Seq,'P',rmfield(P,{'level','tDcap'}));
end
