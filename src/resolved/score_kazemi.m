function score_kazemi()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% THE KAZEMI CLOSURE ON THE SAME RESOLVED CASES.
%
% The Kazemi transfer function with its geometric shape factor and the
% relative permeabilities and capillary pressure of each case has no parameter
% to calibrate. This script scores it on the calibration curve and on every
% case of the validation suite, next to the multirate spectrum and the single
% rate, from the stored resolved series. No resolved run is repeated.
%
% Needs results/res_fit.mat and results/res_validation_*.mat. No MRST.
% Writes results/res_validation_kazemi.mat.

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
F = load('results/res_fit.mat'); O = F.O;
base = struct('muW',1,'muO',5,'nW',2,'nO',2,'SeZero',1,'pcExp',1);
K = struct();
Hs = load('results/res_minc_shells_fit.mat'); i7 = find([Hs.OUT.J] == 7, 1);
[shAl, shB] = shellSpectrum(Hs.OUT(i7).aS, 7);
chk = max(abs((1 - exp(-O.tD*shAl.'))*shB - Hs.OUT(i7).fit));
fprintf('nested shells as a spectrum of 7 rates: largest difference from the chain solution %.1e\n', chk);
SH = struct('al', shAl, 'b', shB);

% ---------------- the calibration curve ----------------
yk = kazemiResponse(O.tD, ones(size(O.tD)), base);
sst = sum((O.rho - mean(O.rho)).^2);
K.cal = struct('rms', sqrt(mean((yk - O.rho).^2)), 'R2', 1 - sum((yk - O.rho).^2)/sst, 'y', yk);
tq = [0.01 0.1 1 10 100 1000];
fprintf('=== calibration curve, %d points ===\n', numel(O.tD));
fprintf('Kazemi, slab shape factor: rms %.4f, R2 %.5f\n', K.cal.rms, K.cal.R2);
fprintf('%8s %10s %10s %10s %10s\n', 'tD', 'resolved', 'Kazemi', 'single', 'multirate');
for q = tq
  fprintf('%8g %10.4f %10.4f %10.4f %10.4f\n', q, interp1(O.tD, O.rho, q), interp1(O.tD, yk, q), ...
          interp1(O.tD, O.rhoS, q), interp1(O.tD, O.rhoM, q));
end
K.cal.at = interp1(O.tD, yk, tq); K.cal.tq = tq;
% the same after the first capillary time only, where the lumped form applies
late = O.tD >= 1;
fprintf('rms over tD >= 1 (%d points): Kazemi %.4f, single %.4f, multirate %.5f\n', nnz(late), ...
        sqrt(mean((yk(late) - O.rho(late)).^2)), sqrt(mean((O.rhoS(late) - O.rho(late)).^2)), sqrt(mean((O.rhoM(late) - O.rho(late)).^2)));
fprintf('rms over tD <  1 (%d points): Kazemi %.4f, single %.4f, multirate %.5f\n', nnz(~late), ...
        sqrt(mean((yk(~late) - O.rho(~late)).^2)), sqrt(mean((O.rhoS(~late) - O.rho(~late)).^2)), sqrt(mean((O.rhoM(~late) - O.rho(~late)).^2)));
K.cal.rmsLate = sqrt(mean((yk(late) - O.rho(late)).^2)); K.cal.rmsEarly = sqrt(mean((yk(~late) - O.rho(~late)).^2));

hdr = '%-40s | %9s %9s %9s | %7s %9s | %7s %9s | %7s %9s\n';
row = '%-40s | %9.2e %9.2e %9.2e | %7.3f %9.2e | %7.3f %9.2e | %7.3f %9.2e\n';
head = @() fprintf(hdr, 'case', 'Kazemi', 'single', 'multi', 'kappa K', 'rms', 'kappa S', 'rms', 'kappa M', 'rms');

% ---------------- rock and fluid ----------------
S = load('results/res_validation_rock.mat'); A = S.A;
fprintf('\n=== ROCK AND FLUID: rms with zero parameters, then the factor and the rms with one ===\n'); head();
for i = 1:numel(A)
  R = rockOf(base, A(i).P);
  k = scoreK(A(i).tD, ones(size(A(i).tD)), A(i).rho, R, SH);
  K.rock(i) = pack(A(i).name, k, A(i).m); %#ok<*AGROW>
  fprintf(row, A(i).name, k.rms0, A(i).m.rmsSa, A(i).m.rmsA, k.kappa, k.rms1, A(i).m.kappaS, A(i).m.rmsSb, A(i).m.kappa, A(i).m.rmsB);
end

% ---------------- geometry ----------------
S = load('results/res_validation_geometry.mat'); Gm = S.Gm;
fprintf('\n=== GEOMETRY ===\n'); head();
k = scoreK(Gm.tD, ones(size(Gm.tD)), Gm.rho, base, SH);
K.geom = pack(Gm.name, k, Gm.m);
fprintf(row, Gm.name, k.rms0, Gm.m.rmsSa, Gm.m.rmsA, k.kappa, k.rms1, Gm.m.kappaS, Gm.m.rmsSb, Gm.m.kappa, Gm.m.rmsB);

% ---------------- forcing ----------------
S = load('results/res_validation_forcing.mat'); Fz = S.Fz;
fprintf('\n=== FORCING ===\n'); head();
for i = 1:numel(Fz)
  k = scoreK(Fz(i).tD, Fz(i).u, Fz(i).rho, base, SH);
  K.forcing(i) = pack(Fz(i).name, k, Fz(i).m);
  fprintf(row, Fz(i).name, k.rms0, Fz(i).m.rmsSa, Fz(i).m.rmsA, k.kappa, k.rms1, Fz(i).m.kappaS, Fz(i).m.rmsSb, Fz(i).m.kappa, Fz(i).m.rmsB);
end

% ---------------- fracture band ----------------
S = load('results/res_validation_dfm.mat'); D = S.D;
fprintf('\n=== RESOLVED FRACTURE BAND ===\n'); head();
for i = 1:numel(D)
  R = rockOf(base, D(i).P);
  k = scoreK(D(i).tD, D(i).u, D(i).rho, R, SH);
  K.dfm(i) = pack(D(i).name, k, D(i).m);
  fprintf(row, D(i).name, k.rms0, D(i).m.rmsSa, D(i).m.rmsA, k.kappa, k.rms1, D(i).m.kappaS, D(i).m.rmsSb, D(i).m.kappa, D(i).m.rmsB);
end

% ---------------- fracture band with no capillary pressure in the fracture ----------------
if exist('results/res_validation_dfm_zero.mat','file')
  S = load('results/res_validation_dfm_zero.mat'); Z = S.Z;
  fprintf('\n=== FRACTURE BAND, no capillary pressure in the fracture: Kazemi, and the single rate in the supply form ===\n');
  fprintf('%-46s | %9s %9s | %7s %9s | %7s %9s\n', 'case', 'Kazemi', 'single', 'kappa K', 'rms', 'kappa S', 'rms');
  kp = logspace(-1.5, 2.5, 401);
  for i = 1:numel(Z)
    R = rockOf(base, Z(i).P); R.fracPc = 'zero';
    k = scoreK(Z(i).tD, Z(i).u, Z(i).rho, R, SH);
    r = @(p) sqrt(mean((p - Z(i).rho).^2));
    s0 = r(kernelSupply(O.ab, 1, Z(i).tD, Z(i).u, 0.1));
    es = arrayfun(@(q) r(kernelSupply(q*O.ab, 1, Z(i).tD, Z(i).u, 0.1)), kp); [s1, is] = min(es);
    K.zero(i) = struct('name', Z(i).name, 'k0', k.rms0, 'k1', k.rms1, 'kK', k.kappa, 's0', s0, 's1', s1, 'kS', kp(is), 'yK', k.y0);
    fprintf('%-46s | %9.2e %9.2e | %7.3f %9.2e | %7.3f %9.2e\n', Z(i).name, k.rms0, s0, k.kappa, k.rms1, kp(is), s1);
  end
  fprintf('median over the %d floods: Kazemi %.3f, single rate in the supply form %.3f; factors %.2f (%.2f to %.2f) and %.2f (%.2f to %.2f)\n', numel(Z), ...
          median([K.zero.k0]), median([K.zero.s0]), median([K.zero.kK]), min([K.zero.kK]), max([K.zero.kK]), median([K.zero.kS]), min([K.zero.kS]), max([K.zero.kS]));
end

% ---------------- summary ----------------
fprintf('\n=== median rms over each group: Kazemi, single, multirate; zero parameters, then one ===\n');
grp = {'rock', K.rock; 'forcing', K.forcing; 'band', K.dfm};
for g = 1:size(grp,1)
  x = grp{g,2};
  fprintf('%-8s (%2d cases): %.3f %.3f %.3f | %.3f %.3f %.3f\n', grp{g,1}, numel(x), median([x.k0]), median([x.s0]), median([x.m0]), ...
          median([x.k1]), median([x.s1]), median([x.m1]));
  fprintf('         nested shells: %.3f | %.3f\n', median([x.h0]), median([x.h1]));
end
fprintf('\n=== time-scale factor over the %d band trajectories: median, and sd of its logarithm ===\n', numel(K.dfm));
nm = {'Kazemi','single rate','nested shells','multirate'}; fld = {'kK','kS','kH','kM'};
for j = 1:4
  v = [K.dfm.(fld{j})];
  K.bandKappa.(fld{j}) = struct('median', median(v), 'meanLog', mean(log(v)), 'sdLog', std(log(v)), 'min', min(v), 'max', max(v));
  fprintf('%-14s median %.2f, range %.2f to %.2f, mean of log %.3f, sd of log %.3f\n', nm{j}, median(v), min(v), max(v), mean(log(v)), std(log(v)));
end
v = [K.rock.kM]; K.rockKappa = struct('sdLog', std(log(v)), 'min', min(v), 'max', max(v));
fprintf('multirate factor over the %d rock and fluid cases: %.2f to %.2f, sd of log %.3f\n', numel(v), min(v), max(v), std(log(v)));
all0 = [K.rock.k0 K.geom.k0 K.forcing.k0 K.dfm.k0; K.rock.s0 K.geom.s0 K.forcing.s0 K.dfm.s0; K.rock.m0 K.geom.m0 K.forcing.m0 K.dfm.m0];
[~, best] = min(all0, [], 1);
fprintf('lowest zero-parameter error: Kazemi in %d cases, single rate in %d, multirate in %d, of %d\n', ...
        nnz(best == 1), nnz(best == 2), nnz(best == 3), size(all0,2));
save('-v7','results/res_validation_kazemi.mat','K');
fprintf('\nSaved: res_validation_kazemi.mat\n');
end

function R = rockOf(base, P)
R = base;
for f = {'muW','muO','nW','nO'}
  if isfield(P, f{1}) && ~isempty(P.(f{1})), R.(f{1}) = P.(f{1}); end
end
if isfield(P,'pcShape') && strcmpi(P.pcShape,'power'), R.pcExp = P.pcExp; end
if isfield(P,'pcShape') && strcmpi(P.pcShape,'mixed'), R.SeZero = P.SeZero; end
if isfield(P,'fracPc') && ~isempty(P.fracPc), R.fracPc = P.fracPc; end
end

function k = scoreK(tD, u, y, R, SH)
% nested shells, zero parameters and one
h0 = kernelResponse(SH.al, SH.b, tD, u);
k.h0 = sqrt(mean((h0 - y).^2));
kp = logspace(-1.5, 2.5, 801); e = zeros(size(kp));
for i = 1:numel(kp), e(i) = sum((kernelResponse(kp(i)*SH.al, SH.b, tD, u) - y).^2); end
[~, ib] = min(e); k.kH = kp(ib);
h1 = kernelResponse(k.kH*SH.al, SH.b, tD, u); k.h1 = sqrt(mean((h1 - y).^2));
y0 = kazemiResponse(tD, u, R, 1);
k.rms0 = sqrt(mean((y0 - y).^2)); k.y0 = y0;
kap = logspace(-1.5, 2.5, 161); e = zeros(size(kap));
for i = 1:numel(kap), e(i) = sum((kazemiResponse(tD, u, R, kap(i)) - y).^2); end
[~, ib] = min(e); k.kappa = kap(ib);
y1 = kazemiResponse(tD, u, R, k.kappa);
k.rms1 = sqrt(mean((y1 - y).^2)); k.y1 = y1;
end

function p = pack(name, k, m)
p = struct('name', name, 'k0', k.rms0, 'k1', k.rms1, 'kK', k.kappa, 's0', m.rmsSa, 's1', m.rmsSb, 'kS', m.kappaS, ...
           'm0', m.rmsA, 'm1', m.rmsB, 'kM', m.kappa, 'yK', k.y0, 'h0', k.h0, 'h1', k.h1, 'kH', k.kH);
end
