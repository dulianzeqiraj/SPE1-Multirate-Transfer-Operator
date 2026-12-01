function [y, m] = kernelResponse(al, b, t, u, m0)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
%KERNELRESPONSE  Matrix response of the multirate operator to a fracture history.
%
%   y = kernelResponse(al, b, t, u) integrates dm_k/dt = al_k (u - m_k) for
%   rates al [1/time], weights b, times t and the history u(t), taken as
%   piecewise linear between the given times and equal to u(1) before t(1),
%   and returns y = sum_k b_k m_k at the times t. The integration is exact for
%   that history, so the result carries no time-stepping error. m0 is the
%   initial state of the modes (default zero).

al = al(:).'; b = b(:); t = t(:); u = u(:);
n = numel(t); J = numel(al);
if nargin < 5 || isempty(m0), m0 = 0; end
m = m0.*ones(1,J); y = zeros(n,1);
tp = 0; up = u(1);
for i = 1:n
  dt = t(i) - tp; a = al*dt;
  e = exp(-a);
  g = ones(size(a)); big = a > 1e-8;
  g(big) = (1 - e(big))./a(big);                 % (1 - exp(-a))/a, one as a -> 0
  m = e.*m + u(i)*(1 - g) + up*(g - e);
  y(i) = m*b;
  tp = t(i); up = u(i);
end
end
