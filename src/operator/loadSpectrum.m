function spec = loadSpectrum()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
%LOADSPECTRUM  The calibrated spectrum of the sector rock, from results/res_fit.mat.
%
%   spec.alN     active rates, in units of the inverse capillary time of the block
%   spec.b       their weights, summing to one
%   spec.ab      best single rate on the same curve
%   spec.tcCoef  capillary time of a block of thickness L, in days per m^2:
%                t_c(L) = tcCoef * L^2 days

S = load('results/res_fit.mat'); O = S.O;
spec = struct('alN', O.al(:), 'b', O.b(:), 'ab', O.ab, 'tcCoef', O.tcCoef);
end
