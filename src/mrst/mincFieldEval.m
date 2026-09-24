function out = mincFieldEval(P)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
%MINCFIELDEVAL  One field-scale MINC forward evaluation, as a function of the
%   fracture statistics. This is run_minc_field.m turned into a callable map
%
%       (fracture spacing, initial aperture, normal stiffness, effective
%        stress, compaction modulus)  ->  (recovery, breakthrough)
%
%   so that the uncertainty in the fracture statistics can be propagated to a
%   field-scale quantity of interest, which is what Reviewer 3 asks for when
%   asking how the tensor coordinates connect to the reported recovery, and
%   what Reviewer 2 asks for in major comment (b).
%
%   The physics chain is the one already used in the article:
%     spacing L      -> block capillary time scale, so the learned spectrum
%                       (dimensionless) is mapped to physical rates;
%     aperture b0,
%     stiffness Kni  -> Barton-Bandis normal closure at the given effective
%                       stress, then the cubic law for fracture permeability;
%     compaction gc  -> stress modulation of the relaxation rates.
%
%   The block time scale is CALIBRATED from the resolved imbibition runs
%   rather than assumed: run_imb_truth advances a block of size Lb for
%   nstep*dt = 60*0.5*(Lb/2)^2 days = 7.5*Lb^2 days, and the spectrum stored
%   in res_fit.mat is expressed in time normalized by exactly that duration.
%   Hence  t_c(L) = TC_COEF * L^2  days  with TC_COEF = 7.5, and the physical
%   rates are alpha_norm / t_c(L).
%
%   Fields of P, all optional, defaults in brackets:
%     L        fracture spacing [m]                                 [2.3094]
%     b0       initial aperture [um]                                [200]
%     Kni      initial normal stiffness [MPa/um]                    [0.08]
%     vmRatio  maximum closure as a fraction of b0                  [0.75]
%     sigEff   effective normal stress [MPa]                        [0]
%     gc       matrix compaction modulus [1/MPa]                    [0.03]
%     nx,ny    areal cells                                          [21 21]
%     Lx,Ly    areal extent [m]                                     [210 210]
%     H        thickness [m]                                        [1]
%     kf0      fracture permeability at zero stress [mD]            [400]
%     phif     fracture porosity                                    [0.02]
%     phim     matrix porosity                                      [0.12]
%     Qinj     injection rate [m3/day]                              [180]
%     Tout     horizon [days], or PVI to set it from pore volume    [120]
%     PVI      if set, overrides Tout with PVI pore volumes injected  []
%     nout     output steps                                         [60]
%     mode     'multirate' or 'singlerate'                    ['multirate']
%     quiet    suppress printing                                    [true]
%
%   The default L is sqrt(40/7.5) = 2.3094 m, the spacing whose capillary time
%   scale is the 40 days hard-coded in run_minc_field, so that the defaults
%   reproduce the published run exactly. That the published MINC deployment
%   implicitly assumes a 2.31 m block is itself worth stating in the article.

TC_COEF = 7.5;                                   % days per m^2, from run_imb_truth

d = struct('L',sqrt(40/TC_COEF),'b0',200,'Kni',0.08,'vmRatio',0.75,'sigEff',0, ...
           'gc',0.03,'nx',21,'ny',21,'Lx',210,'Ly',210,'H',1,'kf0',400, ...
           'phif',0.02,'phim',0.12,'Qinj',180,'Tout',120,'PVI',[], ...
           'nout',60,'mode','multirate','quiet',true,'maxSub',200000,'J',7,'asRate',[]);
if nargin < 1 || isempty(P), P = struct(); end
f = fieldnames(d);
for i = 1:numel(f)
  if ~isfield(P,f{i}) || isempty(P.(f{i})), P.(f{i}) = d.(f{i}); end
end

% ---------------- spectrum, mapped to physical time by the spacing ----------------
if isfield(P,'spec') && ~isempty(P.spec)
  alN = P.spec.alN(:); bw = P.spec.b(:); abS = P.spec.ab;   % passed in, for parfor
else
  S = load('results/res_fit.mat'); O = S.O; st = O.store(2);
  alN = O.alpha; c = st.c; keep = c > 1e-6;
  alN = alN(keep); bw = c(keep)/sum(c(keep)); abS = st.ab;
end
tauBlock = TC_COEF*P.L^2*day;                    % capillary time scale of the block
hSig = exp(-P.gc*P.sigEff);                      % compaction modulation of the rates
chain = false;
switch lower(P.mode)
  case 'multirate'
    al = alN*hSig/tauBlock; b = bw;            % learned spectrum, parallel continua
  case 'singlerate'
    al = abS*hSig/tauBlock; b = 1;             % single-rate (Kazemi) equivalent
  case 'notransfer'
    al = 0; b = 1;                             % fracture flow only, for the cost baseline
  case 'shells'
    % TRUE MINC OF PRUESS AND NARASIMHAN (1985), nested sequential shells with
    % volumes and conductances taken from the block geometry rather than from a
    % learned spectrum. This is the physically derived baseline Reviewer 1 asks
    % for, and it is also what section 5.2 of the article describes, whereas
    % run_minc_field.m implements J PARALLEL continua all connected directly to
    % the fracture.
    %
    % A slab block of half-width a = L/2 is divided into J shells of equal
    % thickness d = a/J, so the volume fractions are 1/J. The matrix capillary
    % diffusivity follows from the resolved imbibition time scale, D = a^2/t_c,
    % so the inter-shell rate is D/d^2 = J^2/t_c and the fracture-to-first-shell
    % rate is twice that, the half-cell distance of a finite-volume face.
    J = P.J;
    b = ones(J,1)/J;
    % The inter-shell rate is CALIBRATED on the same resolved imbibition curve
    % that the learned spectrum is fitted to (fit_minc_shells), not assumed from
    % D = a^2/t_c: the resolved run reaches only R = 0.473 within t_c, so that
    % assumption runs the chain 7.4 times too fast at J = 7.
    if isempty(P.asRate)
      switch J
        case 3,  aR = 2.9565;
        case 7,  aR = 6.6278;
        case 15, aR = 14.0253;
        otherwise
          error('mincFieldEval: no calibrated rate for J = %d, pass asRate', J);
      end
    else
      aR = P.asRate;
    end
    alphaS = aR*hSig/tauBlock;                  % [1/s]
    al = alphaS*ones(J,1);
    chain = true;
  otherwise
    error('mincFieldEval: unknown mode %s', P.mode);
end
al = al(:); b = b(:); J = numel(al);
if chain
  gcond = [2*al(1); al(1:end-1)];               % g_0 to the fracture, then g_k
end

% ---------------- Barton-Bandis closure -> fracture permeability ----------------
% The maximum closure of the Barton-Bandis law cannot exceed the initial
% aperture: a joint closes onto its own asperities, it does not invert. Holding
% v_m at a fixed 150 um while the aperture is an uncertain input violates that
% and drives the aperture to zero for the small apertures and soft joints of the
% campaign, which collapses the fracture pore volume and with it the explicit
% transport step, so a single evaluation never terminates. v_m is therefore a
% FRACTION of the initial aperture, and 0.75 reproduces the published pair
% (b0 = 200 um, v_m = 150 um) exactly while keeping b(sigma') >= 0.25 b0.
vm  = P.vmRatio*P.b0;                            % maximum closure [um]
dv  = P.sigEff/(P.Kni + P.sigEff/vm);            % normal closure [um]
bap = P.b0 - dv;                                 % current aperture [um]
kfR = (bap/P.b0)^3;                              % cubic law ratio
kf  = P.kf0*kfR*milli*darcy;
% The closing fracture also loses pore volume. For a fracture set of spacing L
% the fracture porosity is proportional to the aperture, so it closes in the
% same ratio, phi_f(sigma') = phi_f0 * b(sigma')/b0. This is the channel through
% which the aperture and the normal stiffness reach the field response at all:
% under rate control a uniform permeability multiplier leaves the flux field
% unchanged, so the cubic law alone cannot move the recovery. At zero effective
% stress the ratio is one and the published configuration is recovered exactly.
phifS = P.phif*(bap/P.b0);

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
pv = poreVolume(G,rock); phim = P.phim*G.cells.volumes;
iInj = 1; iProd = P.nx*P.ny;
Qinj = P.Qinj*meter^3/day;
OOIP = sum(pv)*(1-Swc) + sum(phim)*(1-Swc);
PVtot = sum(pv) + sum(phim);
if ~isempty(P.PVI)
  Tout = P.PVI*PVtot/Qinj;                       % horizon from pore volumes injected
else
  Tout = P.Tout*day;
end

% ---------------- sequential pressure, explicit transport + MINC transfer ----------------
Sf = Swc*ones(G.cells.num,1); m = Swc*ones(G.cells.num,J);
a1 = Nn(:,1); a2 = Nn(:,2); nc = G.cells.num;

% The pressure system of run_minc_field is A with row iProd replaced by the
% identity and q(iProd) = 0, so p(iProd) = 0 and the equations of its
% neighbours see that zero. Eliminating that row AND column instead leaves an
% SPD system on the remaining cells with the identical solution, which a
% Cholesky factor solves about seven times faster than the generic LU the
% unsymmetric form forces. Verified against the published run to 1e-6 in
% recovery and to 1e-14 in the pressure field. The index pattern is fixed, so
% it is built once here rather than inside the sub-step loop.
freeC = [1:iProd-1, iProd+1:nc];
nfree = numel(freeC);
mapC = zeros(nc,1); mapC(freeC) = 1:nfree;
iAll = [a1;a2;a1;a2]; jAll = [a1;a2;a2;a1];
kRed = (iAll ~= iProd) & (jAll ~= iProd);
iRed = mapC(iAll(kRed)); jRed = mapC(jAll(kRed));
qFull = zeros(nc,1); qFull(iInj) = Qinj; qRed = qFull(freeC);
nout = P.nout; dtout = Tout/nout;
t = zeros(nout,1); qO = zeros(nout,1); qW = zeros(nout,1); rec = zeros(nout,1); cumO = 0;
nsub = 0;
for no = 1:nout
  tgt = no*dtout; tcur = (no-1)*dtout;
  while tcur < tgt - 1
    nsub = nsub + 1;
    if nsub > P.maxSub
      error(['mincFieldEval: over %d transport sub-steps. mode %s, J %d, L %.3g m, ', ...
             'b0 %.3g um, Kni %.3g MPa/um, sigma %.3g MPa, aperture %.4g um, ', ...
             'phi_f %.4g, shell rate %.4g per day. A parameter set this stiff in the ', ...
             'explicit step is reported, not waited for.'], ...
            P.maxSub, P.mode, J, P.L, P.b0, P.Kni, P.sigEff, bap, phifS, al(1)*86400);
    end
    lamFace = 0.5*(lamt(Sf(a1))+lamt(Sf(a2))); Tm = Tin.*lamFace;
    vAll = [Tm;Tm;-Tm;-Tm];
    Ar = sparse(iRed, jRed, vAll(kRed), nfree, nfree);
    Rc = chol(Ar); pr = Rc\(Rc.'\qRed);
    p = zeros(nc,1); p(freeC) = pr;
    vf = Tm.*(p(a1)-p(a2));
    outflux = accumarray(a1,max(vf,0),[nc 1]) + accumarray(a2,max(-vf,0),[nc 1]);
    dtc = 0.4*min(pv./(outflux+1e-30));
    if chain
      % the explicit shell chain has its own stability limit
      gup = gcond; gdn = [gcond(2:end); 0];
      dtc = min(dtc, 0.4*min(b./(gup+gdn)));
    end
    dtc = min(dtc, tgt-tcur);
    pos = vf>=0; uc = a1.*pos + a2.*(~pos); Fw = vf.*fw(Sf(uc));
    divW = accumarray(a1,Fw,[nc 1]) - accumarray(a2,Fw,[nc 1]);
    src = zeros(nc,1); src(iInj) = Qinj; prd = zeros(nc,1); prd(iProd) = Qinj*fw(Sf(iProd));
    if chain
      % nested shells: only the first shell sees the fracture
      trans = phim.*(gcond(1)*(Sf - m(:,1)));
    else
      trans = phim.*sum((b(:).').*(al(:).').*(Sf-m),2);
    end
    Sf = Sf - dtc./pv.*(divW - src + prd + trans); Sf = min(max(Sf,0),1);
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
    m = min(max(m,0),1);
    fprod = fw(Sf(iProd)); cumO = cumO + Qinj*(1-fprod)*dtc;
    tcur = tcur + dtc;
  end
  fprod = fw(Sf(iProd)); qW(no) = Qinj*fprod; qO(no) = Qinj*(1-fprod);
  t(no) = tgt; rec(no) = cumO/OOIP;
end
wc = qW./(qW+qO+1e-12);
ib = find(wc>0.1,1);
bt = NaN; btPVI = NaN;
if ~isempty(ib)
  bt = t(ib)/day;
  btPVI = Qinj*t(ib)/PVtot;
end

out = struct('t',t,'qO',qO,'qW',qW,'wc',wc,'rec',rec,'recovery',rec(end), ...
             'bt_days',bt,'bt_PVI',btPVI,'OOIP',OOIP,'PVtot',PVtot, ...
             'PVI_end',Qinj*t(end)/PVtot,'nsub',nsub,'tauBlock_days',tauBlock/day, ...
             'kf_ratio',kfR,'aperture_um',bap,'phif',phifS,'J',J,'Tout_days',Tout/day);
if ~P.quiet
  fprintf(['%-11s L=%5.2f m b0=%5.1f um Kni=%5.3f sig=%5.2f MPa | kf/kf0=%.4f ', ...
           'tc=%6.1f d | recovery=%.4f bt=%5.1f d (%.3f PVI)\n'], ...
          P.mode, P.L, P.b0, P.Kni, P.sigEff, kfR, tauBlock/day, rec(end), bt, btPVI);
end
end
