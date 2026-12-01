function y = kernelSupply(al, b, t, u, s0)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
%KERNELSUPPLY  Matrix response of the multirate operator under the supply forcing.
%
%   Each mode relaxes to capillary equilibrium at a rate scaled by a factor f
%   of the normalized fracture saturation u,
%
%       dm_k/dt = al_k f(u) (1 - m_k),    y = sum_k b_k m_k,
%
%   with f = 3x^2 - 2x^3, x = min(u/s0, 1): one wherever the fracture holds
%   water and fading smoothly to zero below s0. s0 = inf gives f = u. The
%   factor is taken at the middle of each interval of the given times, over
%   which the update is exact. For a full step, u = 1, the response is that of
%   kernelResponse.

if nargin < 5 || isempty(s0), s0 = 0.1; end
al = al(:).'; b = b(:); t = t(:); u = u(:);
n = numel(t); m = zeros(1, numel(al)); y = zeros(n,1);
tp = 0; up = u(1);
for i = 1:n
  um = max(0.5*(up + u(i)), 0);
  if isinf(s0), f = um; else, x = min(um/s0, 1); f = x^2*(3 - 2*x); end
  m = 1 - (1 - m).*exp(-al*f*(t(i) - tp));
  y(i) = m*b;
  tp = t(i); up = u(i);
end
end
