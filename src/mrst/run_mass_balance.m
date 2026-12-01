function run_mass_balance()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% WATER BALANCE OF THE SEQUENTIAL SOLVER, FIRST REVISION AGAINST SECOND.
%
% The first revision advanced the transfer explicitly: the fracture lost
% phi_m sum_k b_k alpha_k (S^n - m_k^n) dt while the matrix gained
% phi_m sum_k b_k alpha_k (S^{n+1} - m_k^n) dt, and saturations were clipped to
% [0, 1]. The two amounts differ by a term of first order in dt. This script
% measures the water the scheme creates or destroys, as a fraction of the pore
% volume, for the deployment case, and the same for the implicit conservative
% update that replaces it. It also reports how far the recoveries move.
%
% Needs MRST. Writes results/res_mass_balance.mat.

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
r = mrst_root(); run(fullfile(r,'startup.m'));
mrstModule add ad-core ad-props ad-blackoil incomp

modes = {'multirate','singlerate','shells'};
schemes = {'explicit','implicit'};
fprintf('%-11s %-9s %10s %10s %12s %10s %9s %10s\n', 'closure', 'scheme', 'recovery', ...
        'rec(true)', 'water bal.', 'clipped', 'sub-steps', 'time [s]');
R = struct([]); q = 0;
for im = 1:numel(modes)
  for is = 1:numel(schemes)
    tic;
    o = mincFieldEval(struct('mode',modes{im},'scheme',schemes{is},'nout',600,'PVI',3.5));
    el = toc;
    q = q + 1;
    R(q).mode = modes{im}; R(q).scheme = schemes{is}; R(q).rec = o.recovery; %#ok<*AGROW>
    R(q).recTrue = o.recTrue; R(q).mb = o.mbWaterRel; R(q).nclip = o.nclip;
    R(q).nsub = o.nsub; R(q).bt = o.bt_days; R(q).time = el;
    R(q).range = [o.SfMin o.SfMax o.mMin o.mMax];
    fprintf('%-11s %-9s %10.6f %10.6f %12.3e %10d %9d %10.1f\n', modes{im}, schemes{is}, ...
            o.recovery, o.recTrue, o.mbWaterRel, o.nclip, o.nsub, el);
  end
end
rec = reshape([R.rec], 2, []);                       % rows: explicit, implicit
fprintf('\nrecovery, implicit minus explicit: multirate %+.5f, single-rate %+.5f, shells %+.5f\n', ...
        rec(2,1)-rec(1,1), rec(2,2)-rec(1,2), rec(2,3)-rec(1,3));
fprintf('operator gap single-rate minus multirate: explicit %.4f, implicit %.4f points\n', ...
        100*(rec(1,2)-rec(1,1)), 100*(rec(2,2)-rec(2,1)));
fprintf('shells minus single-rate: explicit %.4f, implicit %.4f points\n', ...
        100*(rec(1,3)-rec(1,2)), 100*(rec(2,3)-rec(2,2)));
fprintf('breakthrough [d]: %s\n', mat2str([R.bt], 4));

% sensitivity of the implicit scheme to the Courant number
fprintf('\n=== implicit scheme, Courant number ===\n');
C = struct([]); q = 0;
for cfl = [0.9 0.45 0.225]
  for im = 1:2
    o = mincFieldEval(struct('mode',modes{im},'cfl',cfl,'nout',600,'PVI',3.5));
    q = q + 1; C(q).cfl = cfl; C(q).mode = modes{im}; C(q).rec = o.recovery; C(q).mb = o.mbWaterRel;
    fprintf('cfl %.3f %-11s recovery %.6f  water balance %.2e  sub-steps %d\n', ...
            cfl, modes{im}, o.recovery, o.mbWaterRel, o.nsub);
  end
end
save('-v7','results/res_mass_balance.mat','R','C');
fprintf('\nSaved: res_mass_balance.mat\n');
fid = fopen('results/done_mass_balance.txt','w'); fprintf(fid,'done\n'); fclose(fid);
end
