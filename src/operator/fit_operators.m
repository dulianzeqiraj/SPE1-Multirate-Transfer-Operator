function fit_operators()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% THE THREE CLOSURES CALIBRATED ON THE SAME RESOLVED UPTAKE.
%
%   multirate     sum_k b_k (1 - exp(-alpha_k tD)), nonnegative weights summing
%                 to one, by nonnegative least squares over 19 log-spaced
%                 rates, two per decade
%   single rate   1 - exp(-a tD), one parameter
%   nested shells a slab in J shells of equal thickness, the first exchanging
%                 with the fracture, one parameter (fit_minc_shells)
%
% All three have the equilibrium amplitude fixed at one. Besides the fit on the
% whole curve, the script reports a held-out test in time: each form is fitted
% on the points up to a dimensionless time tSplit and scored on the later ones.
%
% Needs results/res_imb.mat only. Writes results/res_fit.mat.

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
S = load('results/res_imb.mat'); res = S.res;
r2 = res(2);                                     % the 2 m slab
tD = r2.tD; rho = r2.rho;

% how fine the rate dictionary has to be: weights against accuracy
fprintf('points %d, tD from %.1e to %.0f\n', numel(tD), tD(1), tD(end));
fprintf('%16s %8s %12s %12s\n', 'rates per decade', 'active', 'rms', 'R2');
D = struct([]);
dS = r2.Seq - r2.P.Swc;                          % movable saturation of the calibration rock
for npd = [1 2 3 5 10]
  al = dS*logspace(-5, 4, 9*npd+1).';
  Fd = fitSpectrum(tD, rho, al);
  D(end+1).npd = npd; D(end).J = Fd.J; D(end).rms = Fd.rmsM; D(end).R2 = Fd.R2m; %#ok<AGROW>
  fprintf('%16d %8d %12.3e %12.7f\n', npd, Fd.J, Fd.rmsM, Fd.R2m);
end
NPD = 2;                                         % the dictionary used from here on
alphaDic = dS*logspace(-5, 4, 9*NPD+1).';
F = fitSpectrum(tD, rho, alphaDic);
fprintf('multirate : %d active rates of %d, R2 = %.6f, rms %.2e\n', F.J, numel(F.alpha), F.R2m, F.rmsM);
fprintf('single    : a = %.4g per t_c, R2 = %.5f, rms %.2e\n', F.ab, F.R2s, F.rmsS);
fprintf('%12s %10s\n', 'rate [1/t_c]', 'weight');
for k = 1:F.J, fprintf('%12.4g %10.5f\n', F.al(k), F.b(k)); end

% held out in time: fit early, score late
fprintf('\n%8s %8s | %12s %12s | %12s %12s\n', 'tSplit', 'n fit', 'multi rms', 'single rms', 'multi R2', 'single R2');
H = struct([]);
for q = 1:3
  tS = [1 10 100]; tS = tS(q);
  iF = tD <= tS; iP = ~iF;
  Fh = fitSpectrum(tD(iF), rho(iF), alphaDic);
  pm = (1 - exp(-tD*Fh.al.'))*Fh.b; ps = 1 - exp(-Fh.ab*tD);
  sst = sum((rho(iP) - mean(rho(iP))).^2);
  H(q).tSplit = tS; H(q).nFit = nnz(iF); H(q).nTest = nnz(iP);
  H(q).rmsM = sqrt(mean((pm(iP)-rho(iP)).^2)); H(q).rmsS = sqrt(mean((ps(iP)-rho(iP)).^2));
  H(q).R2m = 1 - sum((pm(iP)-rho(iP)).^2)/sst; H(q).R2s = 1 - sum((ps(iP)-rho(iP)).^2)/sst;
  fprintf('%8g %8d | %12.3e %12.3e | %12.4f %12.4f\n', tS, nnz(iF), H(q).rmsM, H(q).rmsS, H(q).R2m, H(q).R2s);
end

O = struct();
O.alpha = F.alpha; O.c = F.c; O.al = F.al; O.b = F.b; O.ab = F.ab;
O.R2multi = F.R2m; O.R2single = F.R2s; O.rmsMulti = F.rmsM; O.rmsSingle = F.rmsS;
O.dictionaryStudy = D; O.ratesPerDecade = NPD;
O.tD = tD; O.rho = rho; O.rhoM = F.rhoM; O.rhoS = F.rhoS; O.holdout = H;
O.tcCoef = r2.tc_days/r2.L^2;                    % days per m^2, sector rock
O.rock = r2.P; O.Seq = r2.Seq;
save('-v7','results/res_fit_tmp.mat','O');
movefile('results/res_fit_tmp.mat','results/res_fit.mat','f');
fprintf('\nt_c(L) = %.4f L^2 days. Saved: res_fit.mat\n', O.tcCoef);
end
