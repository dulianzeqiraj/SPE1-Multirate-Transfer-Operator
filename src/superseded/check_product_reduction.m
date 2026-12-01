function check_product_reduction()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% Does the field response depend on the initial aperture b0 and the initial
% normal stiffness Kni separately, or only through their product?
%
% The Barton-Bandis closure with a maximum closure set as a fraction of b0 gives
%   b(sigma')/b0 = 1 - sigma' / (Kni b0 + sigma'/0.75),
% so b0 and Kni enter only as Kni*b0, a characteristic closure stress. This
% script checks the claim against the full field solver rather than the
% algebra: three (b0, Kni) pairs with the same product, 16 MPa, at a spacing of
% 6 m and an effective stress of 20 MPa, run to 3.5 pore volumes injected, and a
% fourth pair with a product slightly off, for contrast. It is the reason the
% uncertainty campaign of run_field_uq3 has three axes and not four.
%
% Needs MRST (see mrst_root.m).

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
r = mrst_root(); run(fullfile(r,'startup.m'));
mrstModule add ad-core ad-props ad-blackoil incomp

P = struct('L',6,'sigEff',20,'PVI',3.5);
pairs = [200 0.080; 400 0.040; 100 0.160; 283 0.0565];
rec = zeros(size(pairs,1),1); ar = rec;
fprintf('=== DOES THE FIELD RESPONSE DEPEND ON b0 AND Kni ONLY THROUGH Kni*b0 ? ===\n');
for i = 1:size(pairs,1)
  c = P; c.b0 = pairs(i,1); c.Kni = pairs(i,2);
  o = mincFieldEval(c);
  rec(i) = o.recovery; ar(i) = o.aperture_um/pairs(i,1);
  fprintf('b0=%3d Kni=%.4f (product %.3f MPa): recovery %.8f  aperture ratio %.8f\n', ...
          pairs(i,1), pairs(i,2), prod(pairs(i,:)), rec(i), ar(i));
end
fprintf('largest spread among the three exact-product pairs: %.3e\n', max(abs(rec(1:3)-rec(1))));
end
