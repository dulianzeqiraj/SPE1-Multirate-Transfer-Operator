function F = fitSpectrum(tD, rho, alpha)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
%FITSPECTRUM  Multirate spectrum and best single rate of a normalized uptake.
%
%   F = fitSpectrum(tD, rho) fits rho(tD) = sum_k b_k (1 - exp(-alpha_k tD))
%   by nonnegative least squares over a dictionary of logarithmically spaced
%   rates, with the weights constrained to sum to one, and the single-rate
%   form 1 - exp(-a tD) by a search on a. Both have the equilibrium amplitude
%   fixed at one, so the single rate has one parameter and the multirate form
%   has as many as it has active weights.
%
%   F.al, F.b   active rates and weights (sum to one)
%   F.ab        best single rate
%   F.R2m, F.R2s, F.rmsM, F.rmsS   goodness of fit on the given points
%   F.rhoM, F.rhoS                 fitted curves

tD = tD(:); rho = rho(:);
if nargin < 3 || isempty(alpha), alpha = logspace(-5, 4, 91).'; end
M = 1 - exp(-tD*alpha.');
w = 1e2;                                         % weight of the sum-to-one row
c = lsqnonneg([M; w*ones(1,numel(alpha))], [rho; w]);
keep = c > 1e-6;
F.alpha = alpha; F.c = c;
F.al = alpha(keep); F.b = c(keep)/sum(c(keep));
F.rhoM = (1 - exp(-tD*F.al.'))*F.b;
as = logspace(-5, 4, 4001); best = inf; ab = as(1);
for a = as
  e = sum((1 - exp(-a*tD) - rho).^2);
  if e < best, best = e; ab = a; end
end
F.ab = ab; F.rhoS = 1 - exp(-ab*tD);
sst = sum((rho - mean(rho)).^2);
F.R2m = 1 - sum((F.rhoM - rho).^2)/sst;  F.R2s = 1 - sum((F.rhoS - rho).^2)/sst;
F.rmsM = sqrt(mean((F.rhoM - rho).^2));  F.rmsS = sqrt(mean((F.rhoS - rho).^2));
F.J = numel(F.al);
end
