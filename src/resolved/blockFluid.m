function [fluid, Seq, Se] = blockFluid(P, peCell)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
%BLOCKFLUID  Two-phase fluid of the resolved matrix-block runs: Corey relative
%   permeabilities with end points Swc and Sor, and a capillary pressure of
%   scale Pe that is linear, a power, or mixed-wet in the normalized saturation.
%
%   [fluid, Seq, Se] = blockFluid(P) uses the fields muW, muO [cP], nW, nO,
%   Swc, Sor, Pe [psi], pcShape, pcExp and SeZero of P. Seq is the saturation
%   at which the capillary pressure is zero. With a second argument, a vector
%   with one entry per grid cell, the capillary pressure of each cell is scaled
%   by that entry instead of by one (zero for a fracture cell).

Swc = P.Swc; Sor = P.Sor; den = 1 - Swc - Sor;
Se = @(s) min(max((s - Swc)/den, 0), 1);
fluid = initSimpleADIFluid('phases','WO','mu',[P.muW P.muO]*centi*poise, ...
                           'rho',[1000 1000]*kilogram/meter^3,'n',[2 2]);
fluid.krW  = @(s) Se(s).^P.nW;
fluid.krO  = @(so) (min(max((so - Sor)/den, 0), 1)).^P.nO;
fluid.krOW = fluid.krO;
Pe = P.Pe*psia;
switch lower(P.pcShape)
  case 'linear'
    shape = @(s) 1 - Se(s);           SeZero = 1;
  case 'power'
    shape = @(s) (1 - Se(s)).^P.pcExp; SeZero = 1;
  case 'mixed'
    shape = @(s) 1 - ((s - Swc)/den)/P.SeZero;  SeZero = P.SeZero;
  otherwise
    error('blockFluid: unknown capillary shape %s', P.pcShape);
end
Seq = Swc + SeZero*den;
if nargin < 2 || isempty(peCell)
  fluid.pcOW = @(s) Pe*shape(s);
else
  nc = numel(peCell);
  fluid.pcOW = @(s) Pe*scaleBy(peCell, nc, s).*shape(s);
end
end

function a = scaleBy(peCell, nc, s)
n = numel(value(s));
assert(n == nc, 'blockFluid: capillary pressure asked for %d values, the grid has %d cells', n, nc);
a = peCell;
end
