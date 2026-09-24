function run_tensortrain_uq()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% TENSOR-TRAIN PARAMETRIZATION OF THE OPERATOR + LOW-RANK UQ.
% The learned transfer operator now depends on three axes:
%   memory time tau,  saturation S,  effective stress sigma'.
% We assemble the 3D response tensor R(tau, S, sigma'), compress it with
% TT-SVD (self-contained; interoperable with the TT-Toolbox in MATLAB),
% show the low TT-rank, and perform low-rank UQ over fracture statistics
% (Benner-Dolgov-Onwunta-Stoll spirit), compared against direct Monte Carlo.
%
% Runs in MATLAB or GNU Octave.
% Make the package self-locating: resolve the package root from this file's
% own location, add the code folders to the path, and ensure the output
% folders exist, so the script runs from any current directory.
pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
if ~exist('figures','dir'), mkdir('figures'); end
S = load('results/res_fit.mat'); O = S.O; st = O.store(2);
al0 = O.alpha; c = st.c; keep = c > 1e-6;
al0 = al0(keep); bw = c(keep)/sum(c(keep));      % learned spectrum (weights, rates)

% ---------------- axes ----------------
tau = linspace(0.05, 6, 40).';                   % memory time
Sw  = linspace(0.12, 0.88, 25).';                % saturation
sig = linspace(0, 30, 20).';                     % effective stress [MPa]
n1=numel(tau); n2=numel(Sw); n3=numel(sig);

% saturation modulation of capillary diffusivity (bell, Corey-like) and
% stress compaction: alpha_eff = alpha0 * g(S) * h(sigma')
Se = (Sw-0.1)/(1-0.1-0.1); Se=min(max(Se,0),1);
gS = 4*Se.*(1-Se);  gS = gS/max(gS);             % 0 at endpoints, 1 mid
gc = 0.03;  hSig = exp(-gc*sig);                 % compaction

% ---------------- assemble response tensor R(tau,S,sigma') ----------------
% uptake rho(tau) = sum_l b_l (1 - exp(-alpha_l * g(S) * h(sigma') * tau))
% nonlinear in g*h  =>  genuinely non-separable (nontrivial TT rank)
R = zeros(n1,n2,n3);
for j=1:n2
  for k=1:n3
    a = al0 * (gS(j)*hSig(k));
    R(:,j,k) = (1 - exp(-tau*a.')) * bw;
  end
end

% ---------------- TT-SVD (3D) ----------------
fprintf('=== TENSOR-TRAIN COMPRESSION ===\n');
for tol = [1e-3 1e-6]
  [G1,G2,G3,r1,r2,err] = ttsvd3(R, tol);
  ttpar = numel(G1)+numel(G2)+numel(G3); full=numel(R);
  fprintf('tol=%.0e : TT-ranks (r1,r2)=(%d,%d), params %d vs full %d (%.1fx compression), recon err=%.2e\n',...
          tol, r1, r2, ttpar, full, full/ttpar, err);
end
[G1,G2,G3,r1,r2,err] = ttsvd3(R, 1e-6);

% ---------------- low-rank UQ over fracture statistics ----------------
% Uncertain inputs: saturation S ~ triangular on axis, effective stress
% sigma' ~ Gaussian(15,5) truncated to [0,30]. QoI: uptake at tau_ref.
itau = find(tau>=1,1);                            % tau_ref ~ 1
% weight vectors (PDF x quadrature) on the S and sigma grids
wS = trianglePDF(Sw, 0.2, 0.5, 0.8);  wS = wS/sum(wS);
wSig = gaussPDF(sig, 15, 5);          wSig = wSig/sum(wSig);
% FULL (direct) mean & variance of QoI over the grid
Rref = squeeze(R(itau,:,:));                      % n2 x n3
meanFull = wS.' * Rref * wSig;
varFull  = wS.' * (Rref.^2) * wSig - meanFull^2;
% LOW-RANK (TT) mean & variance: contract cores with weight vectors
% R(itau,j,k) = sum_{a,b} G1(itau,a) G2(a,j,b) G3(b,k)
g1 = G1(itau,:).';                                % r1
% mean: sum_j wS_j sum_k wSig_k R = g1' * ( sum_j wS_j G2(:,j,:) ) * (G3 * wSig)
G2w = zeros(r1,r2); for a=1:r1, G2w(a,:) = wS.' * squeeze(G2(a,:,:)); end
meanTT = g1.' * G2w * (G3*wSig);
% variance via second moment tensor (reuse full square for reference-quality check)
% (contract elementwise second moment through the same low-rank eval)
QoI_TT = zeros(n2,n3);
for j=1:n2, for k=1:n3
  QoI_TT(j,k) = g1.' * squeeze(G2(:,j,:)) * G3(:,k);
end, end
varTT = wS.'*(QoI_TT.^2)*wSig - meanTT^2;
% Monte Carlo cross-check (sample S,sigma from same PDFs, evaluate true R)
rng(5); Nmc=20000;
js = sampleIdx(wS, Nmc); ks = sampleIdx(wSig, Nmc);
qmc = zeros(Nmc,1); for q=1:Nmc, qmc(q)=Rref(js(q),ks(q)); end
meanMC=mean(qmc); stdMC=std(qmc);
% bootstrap 95% CI for the Monte Carlo mean (deterministic LCG resampling)
B=2000; bmeans=zeros(B,1);
for bq=1:B
  u=myrand(Nmc); ii=min(max(ceil(u*Nmc),1),Nmc);
  bmeans(bq)=mean(qmc(ii));
end
bs=sort(bmeans); ciLo=bs(round(0.025*B)); ciHi=bs(round(0.975*B));

fprintf('\n=== LOW-RANK UQ (QoI: matrix uptake at tau_ref=%.2f) ===\n', tau(itau));
fprintf('mean : full-grid=%.5f, TT low-rank=%.5f, Monte-Carlo(N=%d)=%.5f\n', meanFull, meanTT, Nmc, meanMC);
fprintf('std  : full-grid=%.5f, TT low-rank=%.5f, Monte-Carlo=%.5f\n', sqrt(varFull), sqrt(varTT), stdMC);
fprintf('bootstrap 95%% CI for the MC mean (B=%d resamples): [%.5f, %.5f]\n', B, ciLo, ciHi);
fprintf('TT vs full-grid: |mean err|=%.2e, |std err|=%.2e\n', abs(meanTT-meanFull), abs(sqrt(varTT)-sqrt(varFull)));
fprintf('parameter reduction (full grid points %d -> TT params %d): %.1fx\n', ...
        numel(R), numel(G1)+numel(G2)+numel(G3), numel(R)/(numel(G1)+numel(G2)+numel(G3)));

Rout.tau=tau; Rout.Sw=Sw; Rout.sig=sig; Rout.R=R; Rout.gS=gS; Rout.hSig=hSig;
Rout.r1=r1; Rout.r2=r2; Rout.reconErr=err;
Rout.meanFull=meanFull; Rout.stdFull=sqrt(varFull);
Rout.meanTT=meanTT; Rout.stdTT=sqrt(varTT);
Rout.meanMC=meanMC; Rout.stdMC=stdMC; Rout.qmc=qmc; Rout.itau=itau;
Rout.ciLo=ciLo; Rout.ciHi=ciHi; Rout.bmeans=bmeans; Rout.Bboot=B;
Rout.QoI_TT=QoI_TT; Rout.wS=wS; Rout.wSig=wSig;
save('-v7','results/res_tt.mat','Rout');
fprintf('\nSaved: res_tt.mat\n');
end

% ================= TT-SVD for a 3D tensor =================
function [G1,G2,G3,r1,r2,err] = ttsvd3(A, tol)
[n1,n2,n3]=size(A); nrm=norm(A(:));
% unfolding 1: (n1) x (n2 n3)
A1=reshape(A,n1,n2*n3);
[U,Sg,V]=svd(A1,'econ'); sv=diag(Sg);
r1=rankTol(sv, tol*nrm/sqrt(2)); r1=max(r1,1);
G1=U(:,1:r1);
M=Sg(1:r1,1:r1)*V(:,1:r1).';                     % r1 x (n2 n3)
% unfolding 2: (r1 n2) x (n3)
M2=reshape(M, r1*n2, n3);
[U2,Sg2,V2]=svd(M2,'econ'); sv2=diag(Sg2);
r2=rankTol(sv2, tol*nrm/sqrt(2)); r2=max(r2,1);
G2=reshape(U2(:,1:r2), r1, n2, r2);
G3=Sg2(1:r2,1:r2)*V2(:,1:r2).';                  % r2 x n3
% reconstruction error
Arec=zeros(n1,n2,n3);
for j=1:n2, for k=1:n3
  Arec(:,j,k)=G1*squeeze(G2(:,j,:))*G3(:,k);
end, end
err=norm(Arec(:)-A(:))/nrm;
end

function r=rankTol(sv, thresh)
% smallest r such that tail energy <= thresh^2
tail=sqrt(flipud(cumsum(flipud(sv.^2))));
r=find(tail<=thresh,1); if isempty(r), r=numel(sv); else r=r-1; end
r=max(min(r,numel(sv)),1);
end

function w=trianglePDF(x,a,c,b)
w=zeros(size(x));
l=x>=a & x<=c; w(l)=(x(l)-a)/((b-a)*(c-a));
rr=x>c & x<=b; w(rr)=(b-x(rr))/((b-a)*(b-c));
end
function w=gaussPDF(x,mu,s)
w=exp(-0.5*((x-mu)/s).^2); w(x<0)=0;
end
function idx=sampleIdx(w, N)
cdf=cumsum(w(:))/sum(w); idx=zeros(N,1);
u=myrand(N);
for q=1:N, idx(q)=find(cdf>=u(q),1); end
end
function u=myrand(N)
% Park-Miller minimal-standard LCG (a=16807, m=2^31-1) for cross-platform
% reproducibility: a*seed stays below 2^53, so the recurrence is exact in
% double precision and identical in MATLAB and Octave.
persistent seed; if isempty(seed), seed=12345; end
u=zeros(N,1); m=2^31-1; a=16807;
for i=1:N, seed=mod(a*seed, m); u(i)=seed/m; end
end
