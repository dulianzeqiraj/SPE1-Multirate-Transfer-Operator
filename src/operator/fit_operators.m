function fit_operators()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% Single-rate (Kazemi-type) closure versus the learned multirate operator,
% both measured against the resolved MRST imbibition truth. Shows why one
% shape factor cannot capture the two-phase transient while the operator
% with memory can. Includes leave-one-out cross-validation across blocks.
% Make the package self-locating: resolve the package root from this file's
% own location, add the code folders to the path, and ensure the output
% folders exist, so the script runs from any current directory.
pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
if ~exist('figures','dir'), mkdir('figures'); end
S=load('results/res_imb.mat'); res=S.res;
nb=numel(res); Swi=0.1;
alpha=logspace(-1,2,30).';          % rate dictionary (normalized time)

R2single=zeros(nb,1); R2multi=zeros(nb,1);
early=zeros(nb,2);                  % RMS error over the first third
store=struct();
for b=1:nb
  t=res(b).t; R=res(b).R; Rinf=R(end);
  s=[0; t/t(end)];                  % normalized time, with the point (0,0)
  rho=[0; (R-Swi)/(Rinf-Swi)];      % recovery scaled 0->1
  % --- single-rate: rho=1-exp(-a s), grid search over a ---
  as=logspace(-1,2,400); best=inf; ab=as(1);
  for a=as
    f=1-exp(-a*s); e=sum((f-rho).^2);
    if e<best, best=e; ab=a; end
  end
  rho_s=1-exp(-ab*s);
  R2single(b)=1-sum((rho_s-rho).^2)/sum((rho-mean(rho)).^2);
  % --- multirate: rho=sum c_k (1-exp(-alpha_k s)), c_k>=0 ---
  M=1-exp(-s*alpha.');
  c=lsqnonneg(M,rho); rho_m=M*c;
  R2multi(b)=1-sum((rho_m-rho).^2)/sum((rho-mean(rho)).^2);
  % early-time error (where the single-rate fit fails)
  ne=round(numel(s)/3);
  early(b,1)=sqrt(mean((rho_s(1:ne)-rho(1:ne)).^2));
  early(b,2)=sqrt(mean((rho_m(1:ne)-rho(1:ne)).^2));
  store(b).s=s; store(b).rho=rho; store(b).rho_s=rho_s; store(b).rho_m=rho_m;
  store(b).Lb=res(b).Lb; store(b).ab=ab; store(b).c=c;
  fprintf('Lb=%2d m: R2 single-rate=%.5f | R2 multirate=%.6f | early error: single=%.3e multi=%.3e\n', ...
          res(b).Lb, R2single(b), R2multi(b), early(b,1), early(b,2));
end

% --- LOOCV: train the multirate operator on 2 blocks, predict the 3rd ---
fprintf('\nLOOCV (normalized time, multirate operator):\n');
R2loo=zeros(nb,1);
for b=1:nb
  tr=setdiff(1:nb,b);
  Mtr=[]; ytr=[];
  for j=tr, Mtr=[Mtr; 1-exp(-store(j).s*alpha.')]; ytr=[ytr; store(j).rho]; end
  c=lsqnonneg(Mtr,ytr);
  Mte=1-exp(-store(b).s*alpha.'); pred=Mte*c;
  R2loo(b)=1-sum((pred-store(b).rho).^2)/sum((store(b).rho-mean(store(b).rho)).^2);
  fprintf('   held-out block Lb=%2d m: prediction R2=%.6f\n', store(b).Lb, R2loo(b));
end

fprintf('\nSUMMARY: mean single-rate R2=%.5f, mean multirate R2=%.6f, mean LOOCV R2=%.6f\n', ...
        mean(R2single), mean(R2multi), mean(R2loo));
O.store=store; O.R2single=R2single; O.R2multi=R2multi; O.R2loo=R2loo; O.early=early; O.alpha=alpha;
save('-v7','results/res_fit.mat','O');
fprintf('Saved: res_fit.mat\n');
end
