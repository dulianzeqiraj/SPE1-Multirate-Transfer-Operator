function score_forcing(stage)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% WHICH FORCING OF THE KERNEL FITS WHICH FRACTURE FLOW.
%
% The calibrated kernel can be driven by the fracture saturation in two ways.
% In the convolution of a segregated fracture the modes relax to the fracture
% saturation ("target"). In a dispersed fracture flow the whole block face
% sees water, and the modes relax to capillary equilibrium wherever the
% fracture holds water ("supply"). This script scores both, with zero
% parameters and with one time-scale factor, against
%
%   - the rising water level, which is a segregated fracture,
%   - the fracture band with the capillary curve of the matrix in the fracture,
%   - the fracture band with no capillary pressure in the fracture.
%
%   'bands'  runs the waterfloods of the validation suite once more with no
%            capillary pressure in the fracture (needs MRST) and stores them
%   'score'  scores everything from the stored series (no MRST)
%
% Needs results/res_fit.mat, res_validation_forcing.mat, res_validation_dfm.mat.
% Writes results/res_validation_dfm_zero.mat and results/res_forcing_forms.mat.

if nargin < 1 || isempty(stage), stage = 'all'; end
pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
spec = loadSpectrum();
doAll = strcmpi(stage,'all');

if doAll || strcmpi(stage,'bands')
  r = mrst_root(); run(fullfile(r,'startup.m'));
  mrstModule add ad-blackoil ad-core ad-props
  S = load('results/res_validation_dfm.mat'); D = S.D;
  fprintf('=== fracture band, no capillary pressure in the fracture ===\n');
  Z = struct([]);
  for i = 1:numel(D)
    if strcmpi(D(i).P.fracPc, 'zero')
      Z(end+1).name = D(i).name; Z(end).P = D(i).P; Z(end).tD = D(i).tD; Z(end).u = D(i).u; Z(end).rho = D(i).rho; %#ok<*AGROW>
      Z(end).tc_days = D(i).tc_days;
    elseif strcmp(D(i).name, 'reference band')
      continue;                                    % its zero-Pc version is the stored case 'fracture without capillarity'
    else
      P = D(i).P; P.fracPc = 'zero';
      o = dfmBand(P);
      Z(end+1).name = [D(i).name ', zero fracture Pc']; Z(end).P = o.P; Z(end).tD = o.tD; Z(end).u = o.u; Z(end).rho = o.rho;
      Z(end).tc_days = o.tc_days;
    end
    fprintf('%-46s u at tD = 1: %.3f, matrix at the end: %.3f\n', Z(end).name, interp1(Z(end).tD, Z(end).u, 1), Z(end).rho(end));
    save('-v7','results/res_validation_dfm_zero.mat','Z');
  end
end

if doAll || strcmpi(stage,'score')
  A = load('results/res_validation_forcing.mat'); Fz = A.Fz;
  B = load('results/res_validation_dfm.mat'); D = B.D; D = D(~strcmpi(arrayfun(@(d) d.P.fracPc, D, 'uni', 0), 'zero'));
  C = load('results/res_validation_dfm_zero.mat'); Z = C.Z;
  hdr = '%-46s | %9s %9s %9s | %7s %9s | %7s %9s\n';
  row = '%-46s | %9.2e %9.2e %9.2e | %7.3f %9.2e | %7.3f %9.2e\n';
  G = struct();
  sets = {'RISING WATER LEVEL (segregated fracture)', Fz, 'level'
          'FRACTURE BAND, capillary curve of the matrix in the fracture', D, 'bandSame'
          'FRACTURE BAND, no capillary pressure in the fracture', Z, 'bandZero'};
  for g = 1:size(sets,1)
    X = sets{g,2};
    fprintf('\n=== %s: rms with zero parameters, then factor and rms with one ===\n', sets{g,1});
    fprintf(hdr, 'case', 'target', 'supply', 'supply u', 'kappa T', 'rms', 'kappa S', 'rms');
    R = struct([]);
    for i = 1:numel(X)
      tD = X(i).tD; u = X(i).u; y = X(i).rho;
      r = @(p) sqrt(mean((p - y).^2));
      R(i).name = X(i).name;
      R(i).t0 = r(kernelResponse(spec.alN, spec.b, tD, u));
      R(i).s0 = r(kernelSupply(spec.alN, spec.b, tD, u, 0.1));
      R(i).l0 = r(kernelSupply(spec.alN, spec.b, tD, u, inf));
      kap = logspace(-1.5, 2.5, 401); eT = zeros(size(kap)); eS = eT;
      for k = 1:numel(kap)
        eT(k) = r(kernelResponse(kap(k)*spec.alN, spec.b, tD, u));
        eS(k) = r(kernelSupply(kap(k)*spec.alN, spec.b, tD, u, 0.1));
      end
      [R(i).t1, it] = min(eT); R(i).kT = kap(it);
      [R(i).s1, is] = min(eS); R(i).kS = kap(is);
      R(i).yT = kernelResponse(spec.alN, spec.b, tD, u); R(i).yS = kernelSupply(spec.alN, spec.b, tD, u, 0.1);
      fprintf(row, X(i).name, R(i).t0, R(i).s0, R(i).l0, R(i).kT, R(i).t1, R(i).kS, R(i).s1);
    end
    fprintf('median rms, zero parameters: target %.3f, supply %.3f, supply with f = u %.3f; factor: target %.2f (%.2f to %.2f), supply %.2f (%.2f to %.2f)\n', ...
            median([R.t0]), median([R.s0]), median([R.l0]), median([R.kT]), min([R.kT]), max([R.kT]), median([R.kS]), min([R.kS]), max([R.kS]));
    G.(sets{g,3}) = R;
  end
  % sensitivity of the supply form to its fade-out saturation, zero-Pc bands
  fprintf('\nfade-out saturation of the supply form, median rms over the zero-Pc bands: ');
  for s0 = [0.02 0.05 0.1 0.2 0.4]
    e = arrayfun(@(z) sqrt(mean((kernelSupply(spec.alN, spec.b, z.tD, z.u, s0) - z.rho).^2)), Z);
    fprintf('s0 %.2f: %.3f   ', s0, median(e));
  end
  fprintf('\n');
  save('-v7','results/res_forcing_forms.mat','G');
  fprintf('\nSaved: res_forcing_forms.mat\n');
end
end
