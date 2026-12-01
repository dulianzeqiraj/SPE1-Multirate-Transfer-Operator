function compare_tt_interp_r1()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% TENSOR TRAIN AGAINST PLAIN GRID INTERPOLATION, ON THE CAMPAIGN OF THE FIRST
% REVISION.
%
% The first revision compressed the 315 sector runs of a 9 x 7 x 5 grid into a
% tensor train and evaluated the train at 250 independent runs. A reviewer
% asked what the train buys over interpolating the same 315 numbers directly.
% This script answers on the stored campaign, with no new sector run:
%
%   - the tensor train at each tolerance, evaluated as in the first revision
%   - multilinear interpolation of the full grid in the same coordinates
%   - modified Akima interpolation of the full grid
%
% each scored at the same 250 held-out runs, with the number of stored values
% and the time of 100 000 evaluations.
%
% Needs results_r1/uq3_grid.mat and results_r1/uq3_mc.mat and the two
% tensor-train functions in src/superseded. No MRST. Writes
% results/res_tt_vs_interp.mat.

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
Sg = load('results_r1/uq3_grid.mat'); Sm = load('results_r1/uq3_mc.mat');
Y = Sg.Ygrid; ax = Sg.ax; X = Sm.X; Ymc = Sm.Ymc(:);
fprintf('grid %s = %d runs; %d held-out runs; sd of the held-out recovery %.4f\n', ...
        mat2str(size(Y)), numel(Y), numel(Ymc), std(Ymc));

% the coordinates the first revision interpolated in: logarithm on the two
% logarithmically spaced axes, the stress itself on the third
cg = {log(ax{1}(:)), log(ax{2}(:)), ax{3}(:)};
cq = [log(X(:,1)), log(X(:,2)), X(:,3)];
for k = 1:3, cq(:,k) = min(max(cq(:,k), cg{k}(1)), cg{k}(end)); end
Flin = griddedInterpolant(cg, Y, 'linear', 'nearest');
Fmak = griddedInterpolant(cg, Y, 'makima', 'nearest');

rng(7); nBig = 100000;
ib = randi(size(X,1), nBig, 1); Xbig = X(ib,:); cbig = cq(ib,:);

R = struct([]);
fprintf('\n%-34s %8s %10s %10s %10s %12s\n', 'evaluator', 'stored', 'rms', 'bias', 'max', '1e5 evals [s]');
tols = [1e-2 1e-3 1e-4 1e-6];
for i = 1:numel(tols)
  [G, rk] = ttsvd_nd(Y, tols(i));
  e = ttEval(G, ax, X) - Ymc;
  t0 = tic; ttEval(G, ax, Xbig); tt = toc(t0);
  R(end+1).name = sprintf('tensor train, tol %.0e, ranks %s', tols(i), mat2str(rk)); %#ok<AGROW>
  R(end).stored = sum(cellfun(@numel, G)); R(end).rms = sqrt(mean(e.^2)); R(end).bias = mean(e);
  R(end).max = max(abs(e)); R(end).time = tt;
  R(end).dLin = max(abs(ttEval(G, ax, X) - Flin(cq)));
end
e = Flin(cq) - Ymc; t0 = tic; Flin(cbig); tl = toc(t0);
R(end+1).name = 'full grid, multilinear'; R(end).stored = numel(Y); R(end).rms = sqrt(mean(e.^2));
R(end).bias = mean(e); R(end).max = max(abs(e)); R(end).time = tl; R(end).dLin = 0;
e = Fmak(cq) - Ymc; t0 = tic; Fmak(cbig); tm = toc(t0);
R(end+1).name = 'full grid, modified Akima'; R(end).stored = numel(Y); R(end).rms = sqrt(mean(e.^2));
R(end).bias = mean(e); R(end).max = max(abs(e)); R(end).time = tm; R(end).dLin = max(abs(Fmak(cq) - Flin(cq)));
for i = 1:numel(R)
  fprintf('%-34s %8d %10.2e %+10.2e %10.2e %12.3f\n', R(i).name, R(i).stored, R(i).rms, R(i).bias, R(i).max, R(i).time);
end
fprintf('\nlargest difference between the train and the multilinear interpolant at the held-out points:\n');
for i = 1:numel(tols), fprintf('   tol %.0e: %.2e\n', tols(i), R(i).dLin); end
save('-v7','results/res_tt_vs_interp.mat','R','tols');
fprintf('\nSaved: res_tt_vs_interp.mat\n');
end
