function run_minc_field()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% MINC PORT: multi-continuum multirate transfer at FIELD SCALE, giving the
% multirate production curve DIRECTLY (not a bracket of single-rate runs).
% The matrix is represented by J PARALLEL sub-continua (Multiple INteracting
% Continua), each connected to the fracture with rate alpha_k and volume
% fraction b_k -- exactly the learned multirate spectrum. Fracture flow uses
% the MRST grid, transmissibilities and fluid; a sequential pressure solve
% gives the flux field, then an explicit fracture transport + MINC transfer
% step is taken. Single-continuum (J=1) reproduces the classical dual-porosity.
% Make the package self-locating: resolve the package root from this file's
% own location, add the code folders to the path, and ensure the output
% folders exist, so the script runs from any current directory.
pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
if ~exist('figures','dir'), mkdir('figures'); end
MRST_ROOT = mrst_root();                 % locate MRST (see mrst_root.m)
run(fullfile(MRST_ROOT,'startup.m'));
mrstModule add ad-core ad-props ad-blackoil incomp

% learned multirate spectrum (from resolved MRST imbibition)
S=load('results/res_fit.mat'); O=S.O; st=O.store(2);
tauBlock=40*day;                                 % physical matrix imbibition time scale
alL=O.alpha; c=st.c; keep=c>1e-6; alL=alL(keep)/tauBlock; bL=c(keep)/sum(c(keep)); % -> 1/s
aS=st.ab/tauBlock;                               % single-rate (Kazemi) equivalent [1/s]

% ---------------- field model (2D areal, MRST grid/fluid) ----------------
nx=21; ny=21; G=computeGeometry(cartGrid([nx ny],[210 210]*meter));
rock=makeRock(G, 400*milli*darcy, 0.02);         % fracture continuum
Tf=getFaceTransmissibility(G,rock);              % geometric face transmissibility (MRST)
in=all(G.faces.neighbors~=0,2); Nn=G.faces.neighbors(in,:); Tin=Tf(in);
muW=1*centi*poise; muO=5*centi*poise;
Swc=0.1; Sor=0.1;
krw=@(S) max((min((S-Swc)/(1-Swc-Sor),1)),0).^2;
kro=@(S) (1-max(min((S-Swc)/(1-Swc-Sor),1),0)).^2;
lamW=@(S) krw(S)/muW; lamO=@(S) kro(S)/muO; lamt=@(S) lamW(S)+lamO(S);
fw =@(S) lamW(S)./lamt(S);
pv=poreVolume(G,rock); phim=0.12*G.cells.volumes;   % matrix pore volume per cell
iInj=1; iProd=nx*ny;                              % opposite corners (quarter five-spot)
Qinj=180*meter^3/day;                             % injection = production (incompressible)
OOIP=sum(pv)*(1-Swc)+sum(phim)*(1-Swc);

% ---------------- run both operators ----------------
for whichOp=1:2
  if whichOp==1, al=alL(:); b=bL(:); else, al=aS; b=1; end
  J=numel(al);
  Sf=Swc*ones(G.cells.num,1); m=Swc*ones(G.cells.num,J);
  a1=Nn(:,1); a2=Nn(:,2); nc=G.cells.num;
  Tout=120*day; nout=60; dtout=Tout/nout;
  t=zeros(nout,1); qO=zeros(nout,1); qW=zeros(nout,1); rec=zeros(nout,1); cumO=0;
  for no=1:nout
    tgt=no*dtout; tcur=(no-1)*dtout;
    while tcur < tgt-1
      % (1) pressure solve (TPFA, total mobility)
      lamFace=0.5*(lamt(Sf(a1))+lamt(Sf(a2))); Tm=Tin.*lamFace;
      A=sparse([a1;a2;a1;a2],[a1;a2;a2;a1],[Tm;Tm;-Tm;-Tm],nc,nc);
      q=zeros(nc,1); q(iInj)=Qinj; A(iProd,:)=0; A(iProd,iProd)=1; q(iProd)=0;
      p=A\q; vf=Tm.*(p(a1)-p(a2));
      % CFL sub-step
      outflux=accumarray(a1,max(vf,0),[nc 1])+accumarray(a2,max(-vf,0),[nc 1]);
      dtc=0.4*min(pv./(outflux+1e-30)); dtc=min(dtc, tgt-tcur);
      % (2) explicit upwind transport + explicit MINC transfer
      pos=vf>=0; uc=a1.*pos+a2.*(~pos); Fw=vf.*fw(Sf(uc));
      divW=accumarray(a1,Fw,[nc 1])-accumarray(a2,Fw,[nc 1]);
      src=zeros(nc,1); src(iInj)=Qinj; prd=zeros(nc,1); prd(iProd)=Qinj*fw(Sf(iProd));
      trans=phim.*sum((b(:).').*(al(:).').*(Sf-m),2);        % phi_m sum b_k alpha_k (Sf-m_k)
      Sf=Sf - dtc./pv.*(divW - src + prd + trans); Sf=min(max(Sf,0),1);
      for k=1:J, m(:,k)=m(:,k)+dtc*al(k)*(Sf-m(:,k)); end
      m=min(max(m,0),1);
      % producer accounting over sub-step
      fprod=fw(Sf(iProd)); cumO=cumO+Qinj*(1-fprod)*dtc;
      tcur=tcur+dtc;
    end
    fprod=fw(Sf(iProd)); qW(no)=Qinj*fprod; qO(no)=Qinj*(1-fprod);
    t(no)=tgt; rec(no)=cumO/OOIP;
  end
  wc=qW./(qW+qO+1e-12);
  if whichOp==1, MU=struct('t',t,'qO',qO,'qW',qW,'wc',wc,'rec',rec);
  else,          SR=struct('t',t,'qO',qO,'qW',qW,'wc',wc,'rec',rec); end
  ib=find(wc>0.1,1); bt=NaN; if ~isempty(ib), bt=t(ib)/day; end
  tag={'MULTIRATE (MINC, J parallel continua)','SINGLE-RATE (classical DP)'};
  fprintf('%s: breakthrough %.0f d, final wcut=%.3f, recovery=%.3f OOIP\n', tag{whichOp}, bt, wc(end), rec(end));
end
dR=SR.rec(end)-MU.rec(end);
fprintf('\nMINC multirate vs single-rate at field scale: recovery %.3f vs %.3f OOIP (diff %.1f%% OOIP)\n',...
        MU.rec(end), SR.rec(end), 100*dR);

R.MU=MU; R.SR=SR; R.OOIP=OOIP;
save('-v7','results/res_minc.mat','R');
fprintf('Saved: res_minc.mat\n');
end
