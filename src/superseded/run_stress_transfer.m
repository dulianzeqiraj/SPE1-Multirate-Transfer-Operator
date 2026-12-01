function run_stress_transfer()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% STRESS-DEPENDENT MULTIRATE TRANSFER OPERATOR (Barton-Bandis)
% Adds the effective-stress axis to the learned memory operator
% (memory x saturation x stress). Under increasing effective stress:
%   (i)  fractures close by the Barton-Bandis hyperbolic law -> fracture
%        permeability collapses by the cubic law;
%   (ii) matrix compacts -> matrix diffusivity drops -> the whole transfer
%        spectrum alpha_k slows, so the effective shape factor becomes a
%        function of BOTH the time step and the effective stress.
% We build sigma_eff(tau, sigma'), compare matrix uptake at low vs high
% stress, and quantify the error of a stress-blind operator.
%
% Runs in MATLAB or GNU Octave.
% Make the package self-locating: resolve the package root from this file's
% own location, add the code folders to the path, and ensure the output
% folders exist, so the script runs from any current directory.
pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
if ~exist('figures','dir'), mkdir('figures'); end
S = load('results/res_fit.mat'); O = S.O; st = O.store(2);
al0 = O.alpha; c = st.c; keep = c > 1e-6;
al0 = al0(keep); b = c(keep)/sum(c(keep));     % learned spectrum at reference stress

% ---------------- Barton-Bandis normal closure + cubic law ----------------
b0 = 200;  vm = 150;  Kni = 0.08;              % aperture[um], max closure[um], stiffness[MPa/um]
sig = linspace(0, 30, 200).';                  % effective normal stress [MPa]
dv  = sig ./ (Kni + sig/vm);                   % hyperbolic closure (Barton-Bandis)
bap = b0 - dv;                                 % current aperture
kf_ratio = (bap/b0).^3;                        % cubic law permeability ratio
% checks
lim0 = bap(1);  limInf = b0 - vm;              % sigma'=0 -> b0 ; sigma'->inf -> b0-vm
fprintf('=== BARTON-BANDIS CLOSURE + CUBIC LAW ===\n');
fprintf('aperture(0)=%.1f um (ref %.1f), asymptote b0-vm=%.1f um, aperture(30MPa)=%.1f um\n', ...
        lim0, b0, limInf, bap(end));
fprintf('fracture permeability ratio at 30 MPa = %.4f (cubic-law collapse)\n', kf_ratio(end));
fprintf('monotone decreasing aperture: %d\n', all(diff(bap)<0));

% ---------------- matrix compaction -> stress-dependent transfer rate ----------------
gc = 0.03;                                     % matrix permeability modulus [1/MPa]
km_ratio = @(s) exp(-gc*s);                    % k_m(sigma')/k_m0 (compaction)
alpha_of = @(s) al0 * km_ratio(s);             % alpha_k(sigma') = alpha_k0 * k_m ratio

% ---------------- effective shape factor surface sigma_eff(tau, sigma') ----------------
taus = [0.01 0.1 1 10];
sgrid = [0 10 20 30];
sigeff = zeros(numel(taus), numel(sgrid));
for i=1:numel(taus)
  for j=1:numel(sgrid)
    a = alpha_of(sgrid(j));
    sigeff(i,j) = sum(b(:).*a(:)./(1+taus(i)*a(:)));
  end
end
fprintf('\n=== EFFECTIVE SHAPE FACTOR sigma_eff(tau, sigma'') ===\n');
fprintf('%8s', 'tau\\sig'); fprintf('%10.0f', sgrid); fprintf('  MPa\n');
for i=1:numel(taus)
  fprintf('%8.2f', taus(i)); fprintf('%10.4f', sigeff(i,:)); fprintf('\n');
end
fprintf('stress modulation of sigma_eff at tau=1: %.2fx (0->30 MPa)\n', sigeff(3,1)/sigeff(3,end));

% ---------------- matrix uptake at low vs high stress ----------------
s = (0:0.02:6).';
Sm_low  = uptakeStep(alpha_of(5),  b, s);      % low effective stress
Sm_high = uptakeStep(alpha_of(25), b, s);      % high effective stress
% stress-blind prediction of the high-stress case using the low-stress operator
Sm_blind = uptakeStep(alpha_of(5),  b, s);
errBlind = sqrt(mean((Sm_blind - Sm_high).^2)) / sqrt(mean(Sm_high.^2));
fprintf('\n=== MATRIX UPTAKE UNDER STRESS (step in S_f) ===\n');
fprintf('uptake at s=3: low-stress=%.4f, high-stress=%.4f (slower under stress)\n', ...
        interp1(s,Sm_low,3), interp1(s,Sm_high,3));
fprintf('stress-blind operator RMS error vs true high-stress response = %.3e (%.1f%%)\n', ...
        errBlind, 100*errBlind);

R.sig=sig; R.bap=bap; R.kf_ratio=kf_ratio; R.b0=b0; R.vm=vm;
R.taus=taus; R.sgrid=sgrid; R.sigeff=sigeff;
R.s=s; R.Sm_low=Sm_low; R.Sm_high=Sm_high; R.errBlind=errBlind;
R.km_ratio_curve=km_ratio(sig);
save('-v7','results/res_stress.mat','R');
fprintf('\nSaved: res_stress.mat\n');
end

function Sm = uptakeStep(al, b, s)
% backward-Euler multirate uptake driven by a unit step in S_f
J=numel(al); m=zeros(J,1); Sm=zeros(numel(s),1);
for n=2:numel(s)
  ds=s(n)-s(n-1);
  m=(m+ds*al(:).*1)./(1+ds*al(:));
  Sm(n)=b(:).'*m;
end
end
