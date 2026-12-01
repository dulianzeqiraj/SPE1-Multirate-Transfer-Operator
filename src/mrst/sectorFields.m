function [kfM, Lf] = sectorFields(nx, ny, nz, sk, sl, Lmed, seed)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
%SECTORFIELDS  Heterogeneous fracture permeability and spacing of a sector.
%
%   Two independent correlated Gaussian fields, obtained by smoothing white
%   noise over about three cells areally and one layer vertically. The first
%   is turned into a lognormal multiplier of the fracture permeability with
%   unit mean and a standard deviation sk of its logarithm, the second into a
%   lognormal fracture spacing with median Lmed and a standard deviation sl of
%   its logarithm, kept within 2 to 30 m. The seed fixes the realization.

rng(1000 + seed);
g1 = smoothField(randn(nx, ny, nz)); g2 = smoothField(randn(nx, ny, nz));
kfM = exp(sk*g1(:) - sk^2/2);
Lf = min(max(Lmed*exp(sl*g2(:)), 2), 30);
end

function g = smoothField(w)
k = exp(-(-4:4).^2/(2*1.5^2)); k = k/sum(k);
g = convn(convn(w, k(:), 'same'), k(:).', 'same');
kz = [0.25 0.5 0.25]; g = convn(g, reshape(kz, 1, 1, []), 'same');
g = (g - mean(g(:)))/std(g(:));
end
