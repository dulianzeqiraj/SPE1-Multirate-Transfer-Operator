function out = mincFieldEval(P)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
%MINCFIELDEVAL  One sector-scale forward run of the sequential two-continuum
%   solver, as a function of the fracture statistics:
%
%       (fracture spacing, initial aperture, normal stiffness, effective
%        stress, compaction modulus)  ->  (recovery, breakthrough)
%
%   Fracture flow is incompressible two-phase flow on the MRST grid: implicit
%   pressure, explicit upwind saturation with sub-steps under a Courant limit.
%   The matrix is J continua exchanging water for oil with the fracture.
%
%   TRANSFER SCHEME. The second revision replaces the explicit transfer update
%   of the first by the step-eliminated implicit one, which is what Section 2.3
%   and Appendix A of the article describe. Within a sub-step dt, after the
%   advection has produced S_adv, the fracture saturation and the J memory
%   states of a cell solve
%
%       pv (S - S_adv)     = - dt phi_m V sum_k b_k sigma_k (S - m_k^n),
%       m_k^{n+1}          = (m_k^n + dt alpha_k S) / (1 + dt alpha_k),
%       sigma_k            = alpha_k / (1 + dt alpha_k),
%
%   in closed form. The water that leaves the fracture is the water that enters
%   the matrix, to round-off, the update is a convex combination, so no
%   saturation is ever clipped, and it is stable for any dt. The explicit
%   update of the first revision is kept as scheme = 'explicit' so that the
%   difference can be measured (run_mass_balance.m): it evaluated the sink with
%   the old fracture saturation and the matrix gain with the new one, and it
%   clipped saturations to [0, 1].
%
%   TIME SCALE. The spectrum of res_fit.mat is expressed in the capillary time
%   of the block, t_c(L) = phi (Seq - Swc) sqrt(mu_w mu_o) (L/2)^2 / (k Pe) = tcCoef * L^2,
%   with tcCoef in days per m^2 computed for the sector rock by run_imb_truth.
%   The physical rates are kappa * alpha * exp(-gc*sigEff) / t_c(L).
%
%   Fields of P, all optional, defaults in brackets:
%     L        fracture spacing [m]                                 [3]
%     b0       initial aperture [um]                                [200]
%     Kni      initial normal stiffness [MPa/um]                    [0.08]
%     vmRatio  maximum closure as a fraction of b0                  [0.75]
%     sigEff   effective normal stress [MPa]                        [0]
%     gc       matrix compaction modulus [1/MPa]                    [0.03]
%     kappa    calibration factor on the rates                      [1]
%     tauDays  if set, the effective block time in days, overriding
%              L, sigEff, gc and kappa in the rates                 []
%     phifEff  if set, the fracture porosity actually used,
%              overriding the closure                               []
%     nx,ny    areal cells                                          [21 21]
%     Lx,Ly    areal extent [m]                                     [210 210]
%     H        thickness [m]                                        [1]
%     kf0      fracture permeability at zero stress [mD]            [400]
%     phif     fracture porosity at zero stress                     [0.02]
%     phim     matrix porosity                                      [0.12]
%     Qinj     injection rate [m3/day]                              [20]
%     Tout     horizon [days]                                       [1080]
%     PVI      if set, the horizon in pore volumes injected         []
%     pvRef    pore volume that PVI refers to: 'current' (at the
%              given stress) or 'zero' (at zero stress)             ['current']
%     nout     output steps                                         [60]
%     mode     'multirate', 'singlerate', 'shells', 'notransfer'    ['multirate']
%     scheme   'implicit' or 'explicit' (first revision)            ['implicit']
%     cfl      Courant number of the transport sub-step             [0.9]
%     dSp      the pressure is solved again when a fracture saturation
%              has moved by more than dSp since the last solve; 0
%              solves it at every sub-step                          [0.002]
%     forcing  'target': the modes relax to the fracture saturation, the
%              convolution of the segregated fracture; 'supply': the modes
%              relax to capillary equilibrium at rates scaled by a factor f
%              that is one wherever the fracture holds water, the limit of
%              a dispersed fracture flow with no capillary pressure; f fades
%              smoothly to zero below s0, f = 3x^2 - 2x^3 with
%              x = min(s_f/s0, 1). Parallel modes only.             ['target']
%     s0       normalized fracture saturation below which the supply
%              forcing fades                                        [0.1]
%     quiet    suppress printing                                    [true]
%
%   With the defaults, 3.5 pore volumes are injected in about three years.

d = struct('L',3,'b0',200,'Kni',0.08,'vmRatio',0.75,'sigEff',0, ...
           'gc',0.03,'kappa',1,'tauDays',[],'phifEff',[], ...
           'nx',21,'ny',21,'Lx',210,'Ly',210,'H',1,'kf0',400, ...
           'phif',0.02,'phim',0.12,'Qinj',20,'Tout',1080,'PVI',[],'pvRef','current', ...
           'nout',60,'mode','multirate','scheme','implicit','cfl',0.9,'dSp',0.002, ...
           'quiet',true,'maxSub',[],'J',7,'asRate',[],'forcing','target','s0',0.1);
if nargin < 1 || isempty(P), P = struct(); end
f = fieldnames(d);
for i = 1:numel(f)
  if ~isfield(P,f{i}) || isempty(P.(f{i})), P.(f{i}) = d.(f{i}); end
end
explicitScheme = strcmpi(P.scheme,'explicit');
supply = strcmpi(P.forcing,'supply');
if isempty(P.maxSub), P.maxSub = ceil(3e5*(P.nx*P.ny/441)); end

% ---------------- spectrum, mapped to physical time ----------------
if isfield(P,'spec') && ~isempty(P.spec), spec = P.spec; else, spec = loadSpectrum(); end
alN = spec.alN(:); bw = spec.b(:); abS = spec.ab;
if isempty(P.tauDays)
  tauEff = spec.tcCoef*P.L^2*day/(P.kappa*exp(-P.gc*P.sigEff));
else
  tauEff = P.tauDays*day;
end
chain = false;
switch lower(P.mode)
  case 'multirate'
    al = alN/tauEff; b = bw;                   % calibrated spectrum, parallel continua
  case 'singlerate'
    al = abS/tauEff; b = 1;                    % best single rate on the same curve
  case 'notransfer'
    al = 0; b = 1;                             % fracture flow only, for the cost baseline
  case 'shells'
    % Nested shells after Pruess and Narasimhan (1985): a slab of half-width
    % L/2 in J shells of equal thickness, only the first exchanging with the
    % fracture. The inter-shell rate is calibrated on the same resolved
    % imbibition curve as the spectrum (fit_minc_shells).
    J = P.J;
    b = ones(J,1)/J;
    if isempty(P.asRate)
      Sh = load('results/res_minc_shells_fit.mat'); i = find([Sh.OUT.J] == J, 1);
      if isempty(i), error('mincFieldEval: no calibrated rate for J = %d, pass asRate', J); end
      aR = Sh.OUT(i).aS;
    else
      aR = P.asRate;
    end
    al = (aR/tauEff)*ones(J,1);
    chain = true;
  otherwise
    error('mincFieldEval: unknown mode %s', P.mode);
end
al = al(:); b = b(:); J = numel(al);
if chain
  gcond = [2*al(1); al(1:end-1)];               % g_0 to the fracture, then between shells
end
if supply && (chain || explicitScheme)
  error('mincFieldEval: the supply forcing is implemented for parallel modes and the implicit scheme');
end

% ---------------- Barton-Bandis closure -> fracture permeability, porosity ----------------
% The maximum closure is a fraction of the initial aperture, 0.75 reproducing
% the pair (b0 = 200 um, v_m = 150 um). The fracture porosity closes in the
% ratio of the aperture, phi_f = phi_f0 b/b0.
vm  = P.vmRatio*P.b0;                            % maximum closure [um]
dv  = P.sigEff/(P.Kni + P.sigEff/vm);            % normal closure [um]
bap = P.b0 - dv;                                 % current aperture [um]
kfR = (bap/P.b0)^3;                              % cubic law ratio
kf  = P.kf0*kfR*milli*darcy;
if isempty(P.phifEff), phifS = P.phif*(bap/P.b0); else, phifS = P.phifEff; end

% ---------------- grid, rock, fluid ----------------
G = computeGeometry(cartGrid([P.nx P.ny 1],[P.Lx P.Ly P.H]*meter));
rock = makeRock(G, kf, phifS);
Tf = getFaceTransmissibility(G,rock);
in = all(G.faces.neighbors~=0,2); Nn = G.faces.neighbors(in,:); Tin = Tf(in);
muW = 1*centi*poise; muO = 5*centi*poise;
Swc = 0.1; Sor = 0.1;
krw = @(s) max((min((s-Swc)/(1-Swc-Sor),1)),0).^2;
kro = @(s) (1-max(min((s-Swc)/(1-Swc-Sor),1),0)).^2;
lamW = @(s) krw(s)/muW; lamO = @(s) kro(s)/muO; lamt = @(s) lamW(s)+lamO(s);
fw = @(s) lamW(s)./lamt(s);
sg = linspace(Swc,1-Sor,4001); dfwMax = max(diff(fw(sg))./diff(sg));   % fastest wave
pv = poreVolume(G,rock); phimV = P.phim*G.cells.volumes;
iInj = 1; iProd = P.nx*P.ny;
Qinj = P.Qinj*meter^3/day;
PVtot  = sum(pv) + sum(phimV);
PVzero = sum(P.phif*G.cells.volumes) + sum(phimV);
OOIP = PVtot*(1-Swc);
if ~isempty(P.PVI)
  if strcmpi(P.pvRef,'zero'), Tout = P.PVI*PVzero/Qinj; else, Tout = P.PVI*PVtot/Qinj; end
else
  Tout = P.Tout*day;
end

% ---------------- sequential pressure, explicit transport, transfer ----------------
Sf = Swc*ones(G.cells.num,1); m = Swc*ones(G.cells.num,J);
a1 = Nn(:,1); a2 = Nn(:,2); nc = G.cells.num;

% Pressure: the producer cell is held at p = 0. Eliminating its row and column
% leaves a symmetric positive definite system, solved by a Cholesky factor.
freeC = [1:iProd-1, iProd+1:nc];
nfree = numel(freeC);
mapC = zeros(nc,1); mapC(freeC) = 1:nfree;
iAll = [a1;a2;a1;a2]; jAll = [a1;a2;a2;a1];
kRed = (iAll ~= iProd) & (jAll ~= iProd);
iRed = mapC(iAll(kRed)); jRed = mapC(jAll(kRed));
qFull = zeros(nc,1); qFull(iInj) = Qinj; qRed = qFull(freeC);
nout = P.nout; dtout = Tout/nout;
t = zeros(nout,1); qO = zeros(nout,1); qW = zeros(nout,1); rec = zeros(nout,1);
cumO = 0; cumOtrue = 0; cumWin = 0; cumWout = 0; nclip = 0; nsub = 0; npres = 0;
needP = true; Sref = Sf;
W0 = sum(pv.*Sf) + sum(phimV.*(m*b));
src = zeros(nc,1); src(iInj) = Qinj;
for no = 1:nout
  tgt = no*dtout; tcur = (no-1)*dtout;
  while tcur < tgt - 1
    nsub = nsub + 1;
    if nsub > P.maxSub
      error(['mincFieldEval: over %d transport sub-steps. mode %s, J %d, L %.3g m, ', ...
             'b0 %.3g um, Kni %.3g MPa/um, sigma %.3g MPa, aperture %.4g um, ', ...
             'phi_f %.4g. A parameter set this stiff is reported, not waited for.'], ...
            P.maxSub, P.mode, J, P.L, P.b0, P.Kni, P.sigEff, bap, phifS);
    end
    if needP
      lamFace = 0.5*(lamt(Sf(a1))+lamt(Sf(a2))); Tm = Tin.*lamFace;
      vAll = [Tm;Tm;-Tm;-Tm];
      Ar = sparse(iRed, jRed, vAll(kRed), nfree, nfree);
      Rc = chol(Ar); pr = Rc\(Rc.'\qRed);
      p = zeros(nc,1); p(freeC) = pr;
      vf = Tm.*(p(a1)-p(a2));
      outflux = accumarray(a1,max(vf,0),[nc 1]) + accumarray(a2,max(-vf,0),[nc 1]);
      if explicitScheme
        dtBase = 0.4*min(pv./(outflux+1e-30));   % as in the first revision
        if chain
          gup = gcond; gdn = [gcond(2:end); 0];
          dtBase = min(dtBase, 0.4*min(b./(gup+gdn)));
        end
      else
        dtBase = P.cfl*min(pv./(dfwMax*outflux+1e-30));
      end
      pos = vf>=0; uc = a1.*pos + a2.*(~pos);
      npres = npres + 1; Sref = Sf; needP = (P.dSp <= 0);
    end
    dtc = min(dtBase, tgt-tcur);
    Fw = vf.*fw(Sf(uc));
    divW = accumarray(a1,Fw,[nc 1]) - accumarray(a2,Fw,[nc 1]);
    fprodOld = fw(Sf(iProd));
    prd = zeros(nc,1); prd(iProd) = Qinj*fprodOld;
    if explicitScheme
      % ---- first revision: explicit sink, matrix gain with the new S, clipping
      if chain
        trans = phimV.*(gcond(1)*(Sf - m(:,1)));
      else
        trans = phimV.*sum((b(:).').*(al(:).').*(Sf-m),2);
      end
      Sf = Sf - dtc./pv.*(divW - src + prd + trans);
      nclip = nclip + nnz(Sf < 0 | Sf > 1);
      Sf = min(max(Sf,0),1);
      if chain
        mn = m;
        for k = 1:J
          up = (k==1).*(Sf) + (k>1).*m(:,max(k-1,1));
          fin = gcond(k)*(up - m(:,k));
          if k < J, fout = gcond(k+1)*(m(:,k) - m(:,k+1)); else, fout = 0; end
          mn(:,k) = m(:,k) + dtc*(fin - fout)/b(k);
        end
        m = mn;
      else
        for k = 1:J, m(:,k) = m(:,k) + dtc*al(k)*(Sf-m(:,k)); end
      end
      nclip = nclip + nnz(m < 0 | m > 1);
      m = min(max(m,0),1);
      cumO = cumO + Qinj*(1-fw(Sf(iProd)))*dtc;  % accounting of the first revision
    else
      % ---- second revision: advection, then the implicit conservative transfer
      Sadv = Sf - dtc./pv.*(divW - src + prd);
      cc = dtc*phimV./pv;
      if supply
        % each mode relaxes to equilibrium, 1 - Sor, at a rate scaled by the
        % water the fracture holds after the advection; the water drawn is
        % limited to the water present, and what the fracture loses the matrix gains
        sfn = min(max((Sadv - Swc)/(1 - Swc - Sor), 0), 1);
        xS = min(sfn/P.s0, 1);
        fS = xS.^2.*(3 - 2*xS);
        dfa = dtc*(fS*al.');
        mNew = (m + dfa*(1 - Sor))./(1 + dfa);
        dW = (phimV./pv).*((mNew - m)*b);
        lim = min(1, max(Sadv - Swc, 0)./max(dW, 1e-300));
        m = m + lim.*(mNew - m);
        Sf = Sadv - lim.*dW;
      elseif chain
        [Sf, m] = chainSolve(Sadv, m, cc, dtc, gcond, b);
      else
        sig = al./(1 + dtc*al);                  % J x 1
        Sf = (Sadv + cc.*(m*(b.*sig)))./(1 + cc*sum(b.*sig));
        m = (m + dtc*(Sf*al.'))./(1 + dtc*al.');
      end
      cumO = cumO + Qinj*(1-fprodOld)*dtc;
    end
    cumOtrue = cumOtrue + Qinj*(1-fprodOld)*dtc; % oil that the transport removed
    cumWout = cumWout + Qinj*fprodOld*dtc;
    cumWin = cumWin + Qinj*dtc;
    tcur = tcur + dtc;
    if ~needP && max(abs(Sf - Sref)) > P.dSp, needP = true; end
  end
  fprod = fw(Sf(iProd)); qW(no) = Qinj*fprod; qO(no) = Qinj*(1-fprod);
  t(no) = tgt; rec(no) = cumO/OOIP;
end
W1 = sum(pv.*Sf) + sum(phimV.*(m*b));
mbW = (W1 - W0) - (cumWin - cumWout);            % water created by the scheme [m3]
wc = qW./(qW+qO+1e-12);
ib = find(wc>0.1,1);
bt = NaN; btPVI = NaN;
if ~isempty(ib)
  bt = t(ib)/day;
  btPVI = Qinj*t(ib)/PVtot;
end

out = struct('t',t,'qO',qO,'qW',qW,'wc',wc,'rec',rec,'recovery',rec(end), ...
             'bt_days',bt,'bt_PVI',btPVI,'OOIP',OOIP,'PVtot',PVtot,'PVzero',PVzero, ...
             'PVI_end',Qinj*t(end)/PVtot,'nsub',nsub,'tauEff_days',tauEff/day, ...
             'kf_ratio',kfR,'aperture_um',bap,'phif',phifS,'J',J,'Tout_days',Tout/day, ...
             'cumO',cumO,'recTrue',cumOtrue/OOIP,'mbWater',mbW,'mbWaterRel',mbW/PVtot, ...
             'nclip',nclip,'npres',npres,'omega',sum(pv)/PVtot,'Lambda',(PVtot/Qinj)/tauEff, ...
             'SfMin',min(Sf),'SfMax',max(Sf),'mMin',min(m(:)),'mMax',max(m(:)));
if ~P.quiet
  fprintf(['%-11s %-8s L=%5.2f m sig=%5.2f MPa | tau=%7.1f d omega=%.4f | ', ...
           'recovery=%.5f bt=%5.2f d | water balance %.2e PV, clipped %d\n'], ...
          P.mode, P.scheme, P.L, P.sigEff, tauEff/day, out.omega, rec(end), bt, ...
          out.mbWaterRel, nclip);
end
end

% ---------------------------------------------------------------- helpers
function [S, m] = chainSolve(Sadv, m, cc, dt, g, b)
% Implicit step of the nested-shell chain, one tridiagonal system per cell,
% solved for all cells at once by the Thomas algorithm. Unknowns per cell are
% (S, m_1, ..., m_J); g(1) couples the fracture to the first shell and g(k+1)
% couples shell k to shell k+1.
J = numel(b); nc = numel(Sadv);
lo = zeros(1,J+1); up = zeros(1,J+1); di = ones(nc,J+1);
rhs = [Sadv, m];
di(:,1) = 1 + cc*g(1); upS = -cc*g(1);           % fracture row, cell dependent
for k = 1:J
  gin = g(k); if k < J, gout = g(k+1); else, gout = 0; end
  lo(k+1) = -dt*gin/b(k);
  up(k+1) = -dt*gout/b(k);
  di(:,k+1) = 1 + dt*(gin+gout)/b(k);
end
% forward elimination
cp = zeros(nc,J+1); dp = zeros(nc,J+1);
cp(:,1) = upS./di(:,1); dp(:,1) = rhs(:,1)./di(:,1);
for k = 2:J+1
  den = di(:,k) - lo(k)*cp(:,k-1);
  cp(:,k) = up(k)./den;
  dp(:,k) = (rhs(:,k) - lo(k)*dp(:,k-1))./den;
end
z = zeros(nc,J+1); z(:,J+1) = dp(:,J+1);
for k = J:-1:1
  z(:,k) = dp(:,k) - cp(:,k).*z(:,k+1);
end
S = z(:,1); m = z(:,2:end);
end
