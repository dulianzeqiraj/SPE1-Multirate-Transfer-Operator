function run_dfm_oos()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% OUT-OF-SAMPLE TEST OF THE OPERATOR AGAINST THE RESOLVED DFM REFERENCE.
%
% Reviewer 2 (major 2a) and Reviewer 3 (comment 4) ask whether any operator
% parameter is adjusted using the validation data. In run_dfm_reference the
% multirate weights are obtained by lsqnonneg ON the DFM response itself, and
% the single-rate rate and amplitude are likewise fitted on it, so that
% comparison measures how well each FORM can represent the resolved response,
% with free weights against 2 parameters. It is not a test of prediction.
% This script adds the tests that are:
%
%   A  in-sample multirate fit    : weights fitted on the DFM response
%   B  in-sample single-rate fit  : rate and amplitude fitted on it
%   C  FROZEN spectrum, 0 fitted  : the (b, alpha) learned on the independent
%      capillary imbibition problem, driven by the resolved fracture
%      saturation, modes started at the resolved initial matrix saturation
%   D  FROZEN shape, 1 scalar     : as C with one time-scale factor kappa
%
% Each form is then scored by a rolling-origin split: calibrated on the first
% half of the resolved series and scored on the second half, which is the test
% that distinguishes a real advantage from extra free parameters.
%
% Needs results/res_dfm.mat and results/res_fit.mat only. No MRST.

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end

D = load('results/res_dfm.mat'); R = D.R;
F = load('results/res_fit.mat'); O = F.O; st = O.store(2);
u = R.swf(:); y = R.swm(:); t = R.t(:); n = numel(t);
tn = t/t(end);
al0 = O.alpha; c = st.c; keep = c > 1e-6;
alIm = al0(keep); bIm = c(keep)/sum(c(keep));     % spectrum learned on imbibition

fprintf('DFM series: %d points, Swf %.4f -> %.4f, Swm %.4f -> %.4f\n', ...
        n, u(1), u(end), y(1), y(end));
fprintf('imbibition spectrum: %d modes, alpha in [%.4g, %.4g]\n', numel(alIm), min(alIm), max(alIm));

% ---------------- precomputed design columns (independent of y) ----------------
alDic = logspace(-0.5,2.5,30).';
Phi   = modeResponse(alDic, u, tn, 0);            % n x 30, as published
asGrid = logspace(-0.5,2.5,400).';
Csing = modeResponse(asGrid, u, tn, 0);           % n x 400 single-rate candidates
kapGrid = logspace(-2,2,400).';
Cfroz = zeros(n, numel(kapGrid));                 % n x 400 frozen-shape candidates
for i = 1:numel(kapGrid)
  Cfroz(:,i) = frozenPredict(alIm, bIm, u, tn, kapGrid(i), y(1));
end
yC = frozenPredict(alIm, bIm, u, tn, 1, y(1));    % zero-parameter prediction

% ---------------- point estimates ----------------
[R2A, yA, wA]   = fitMulti(Phi, y);
[R2B, yB, ~]    = fitScaled(Csing, y);
R2C             = r2(y, yC);
[R2D, yD, iD]   = pickBest(Cfroz, y);
kBest = kapGrid(iD);

fprintf('\n=== IN SAMPLE (parameters fitted on the validation data) ===\n');
fprintf('A multirate, %2d active weights of 30 : R2 = %.6f\n', nnz(wA>1e-12), R2A);
fprintf('B single rate, 2 free parameters     : R2 = %.6f\n', R2B);
fprintf('\n=== OUT OF SAMPLE (spectrum learned on the independent imbibition problem) ===\n');
fprintf('C frozen spectrum, 0 fitted parameters : R2 = %.6f\n', R2C);
fprintf('D frozen shape, 1 scalar (kappa = %.4f)  : R2 = %.6f\n', kBest, R2D);

nameList = {'A multirate in sample','B single rate in sample', ...
            'C frozen, 0 parameters','D frozen shape, 1 scalar'};
vals = [R2A R2B R2C R2D];

% ---------------- rolling-origin split: fit on the first half, predict the rest ----------------
% A residual bootstrap is not used here. For a misspecified model it generates
% the synthetic series FROM the model, so the refitted R2 comes out above the
% value attained on the real data, which is an artefact and not an interval.
% The question the reviewers ask is whether the in-sample advantage survives
% prediction, and the honest test for a causal convolution model is a time
% split: calibrate on the early part of the resolved series and score the rest.
nFit = floor(n/2); iF = 1:nFit; iP = nFit+1:n;
wH   = lsqnonneg(Phi(iF,:), y(iF));   pA = Phi*wH;
[~,~,iB] = fitScaled(Csing(iF,:), y(iF));
aB   = (Csing(iF,iB).'*y(iF))/sum(Csing(iF,iB).^2); pB = Csing(:,iB)*aB;
pC   = yC;
[~,~,iDh] = pickBest(Cfroz(iF,:), y(iF)); pD = Cfroz(:,iDh);
preds = {pA, pB, pC, pD};
fprintf('\n=== ROLLING ORIGIN: calibrate on points 1 to %d, score points %d to %d ===\n', nFit, nFit+1, n);
fprintf('%-26s %12s %12s %12s\n','model','R2 in fit','R2 held out','RMSE held out');
holdout = zeros(4,3);
for f = 1:4
  p = preds{f};
  holdout(f,:) = [r2(y(iF),p(iF)), r2(y(iP),p(iP)), sqrt(mean((y(iP)-p(iP)).^2))];
  fprintf('%-26s %12.6f %12.6f %12.4e\n', nameList{f}, holdout(f,1), holdout(f,2), holdout(f,3));
end
fprintf('kappa calibrated on the first half: %.4f (full series: %.4f)\n', kapGrid(iDh), kBest);

% ---------------- information criterion ----------------
fprintf('\n=== AICc (prices the free parameters of each fit) ===\n');
fits = {yA, yB, yC, yD};
kk = [nnz(wA>1e-12) 2 0 1];
for f = 1:4
  rss = sum((y-fits{f}).^2);
  k = kk(f) + 1;
  aic = n*log(rss/n) + 2*k;
  if n-k-1 > 0, aic = aic + 2*k*(k+1)/(n-k-1); end
  fprintf('%-26s k = %2d   RSS = %.3e   AICc = %9.2f\n', nameList{f}, kk(f), rss, aic);
end

X.t=t; X.u=u; X.y=y; X.yA=yA; X.yB=yB; X.yC=yC; X.yD=yD;
X.R2=vals; X.holdout=holdout; X.kappa=kBest; X.nw=nnz(wA>1e-12); X.names={nameList{:}};
X.pA=pA; X.pB=pB; X.nFit=nFit;                  % the rolling-origin predictions, for the figure
X.alIm=alIm; X.bIm=bIm;
save('-v7','results/res_dfm_oos.mat','X');
fprintf('\nSaved: res_dfm_oos.mat\n');
end

% ---------------------------------------------------------------- helpers
function [v, yh, w] = fitMulti(Phi, y)
w = lsqnonneg(Phi, y); yh = Phi*w; v = r2(y, yh);
end

function [v, yh, i] = fitScaled(C, y)
% best single column with a free linear amplitude
a = (C.'*y)./sum(C.^2,1).';
E = sum((C.*a.' - y).^2, 1);
[~,i] = min(E); yh = C(:,i)*a(i); v = r2(y, yh);
end

function [v, yh, i] = pickBest(C, y)
% best column, no amplitude freedom (the operator fixes the amplitude)
E = sum((C - y).^2, 1);
[~,i] = min(E); yh = C(:,i); v = r2(y, yh);
end

function Phi = modeResponse(al, u, tn, m0)
np = numel(tn); Phi = zeros(np, numel(al));
for j = 1:numel(al)
  m = m0;
  for k = 1:np
    if k == 1, dtl = tn(1); else, dtl = tn(k)-tn(k-1); end
    m = (m + dtl*al(j)*u(k))/(1 + dtl*al(j));
    Phi(k,j) = m;
  end
end
end

function yp = frozenPredict(al, b, u, tn, kappa, m0)
a = kappa*al(:); np = numel(tn); m = m0*ones(numel(a),1); yp = zeros(np,1);
for k = 1:np
  if k == 1, dtl = tn(1); else, dtl = tn(k)-tn(k-1); end
  m = (m + dtl*a*u(k))./(1 + dtl*a);
  yp(k) = b(:).'*m;
end
end

function v = r2(y, yh)
v = 1 - sum((yh-y).^2)/sum((y-mean(y)).^2);
end

function rb = blockResample(res, L)
n = numel(res); nb = ceil(n/L); rb = zeros(nb*L,1);
for i = 1:nb
  s = randi(n-L+1);
  rb((i-1)*L+(1:L)) = res(s:s+L-1);
end
rb = rb(1:n);
end
