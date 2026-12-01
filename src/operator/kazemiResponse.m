function y = kazemiResponse(tD, u, R, kappa)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
%KAZEMIRESPONSE  Matrix response of the Kazemi transfer function to a fracture
%   history, in the incompressible countercurrent limit.
%
%   The Kazemi closure exchanges each phase at the rate
%   sigma k_m (k_r/mu)_upstream (p_f - p_m), with the water mobility taken at
%   the fracture saturation and the oil mobility at the matrix saturation, and
%   with zero capillary pressure in the fracture. When the fluids are
%   incompressible, water in equals oil out, the matrix pressure adjusts, and
%   the water rate is sigma k_m L_w L_o/(L_w + L_o) P_c(S_m). With the
%   geometric shape factor sigma = 1/L_c^2 (4/L^2 for a slab, 8/L^2 for a
%   square block) and time in units of the capillary time of the block, the
%   normalized matrix saturation r obeys
%
%       dr/dtD = kappa sqrt(mu_w mu_o) L_w(u) L_o(r) / (L_w(u) + L_o(r)) pc(r),
%
%       L_w(u) = u^nW / mu_w,   L_o(r) = (1 - r SeZero)^nO / mu_o,
%       pc(r)  = (1 - r)^pcExp,
%
%   where u is the normalized fracture saturation. With R.fracPc = 'same' the
%   fracture has the capillary curve of the matrix, the driving force is
%   pc(r) - pc(u), and the mobilities are taken upstream of each phase. There
%   is nothing to calibrate: kappa = 1 is the closure as it stands, and another
%   value rescales its time.
%
%   y = kazemiResponse(tD, u, R, kappa) returns r at the times tD for the
%   history u, taken as piecewise linear and equal to u(1) before tD(1). R has
%   the fields muW, muO [cP], nW, nO, SeZero (1 for a water-wet rock), pcExp
%   (1 for a linear capillary curve) and, optionally, fracPc ('zero' or 'same').

if nargin < 4 || isempty(kappa), kappa = 1; end
if ~isfield(R,'fracPc') || isempty(R.fracPc), R.fracPc = 'zero'; end
tD = tD(:); u = u(:);
tt = [0; tD]; uu = [u(1); u];
c = kappa*sqrt(R.muW*R.muO);
same = strcmpi(R.fracPc,'same');
rhs = @(t, r) c*rate(interp1(tt, uu, t, 'linear', uu(end)), r, R, same);
opt = odeset('RelTol', 1e-8, 'AbsTol', 1e-11, 'MaxStep', max(tD)/50);
[~, y] = ode15s(rhs, tt, 0, opt);
y = y(2:end);
end

function q = rate(u, r, R, same)
% driving force: matrix capillary pressure minus that of the fracture, in units of Pe
pcm = max(1 - r, 0).^R.pcExp;
if same, pcf = max(1 - u, 0).^R.pcExp; else, pcf = 0; end
d = pcm - pcf;
if d >= 0                                        % water into the matrix, oil out of it
  lw = max(u, 0).^R.nW/R.muW;
  lo = max(1 - r*R.SeZero, 0).^R.nO/R.muO;
else                                             % the reverse
  lw = max(r*R.SeZero, 0).^R.nW/R.muW;
  lo = max(1 - u, 0).^R.nO/R.muO;
end
q = lw.*lo./(lw + lo + 1e-300).*d;
end
