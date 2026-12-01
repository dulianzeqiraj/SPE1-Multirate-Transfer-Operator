function figuresUQ()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% Figure 8 of the article: the recovery of the slab sector as a function of
% two groups, and its distribution.
%   (a) recovery against the interporosity number at a storativity ratio of
%       0.143, five closures
%   (b) interpolated against directly simulated recovery at the Monte Carlo samples
%   (c) cumulative distribution of the recovery, seven uncertain inputs
%   (d) first-order variance shares of the seven inputs, multirate closure in
%       its two forms
%
% Solid lines are the target form, dashed lines the supply form.
%
% Needs results/uq_surface_grid.mat, uq_surface_grid_supply.mat,
% uq_surface_mc.mat and uq_analysis.mat.

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
S = figStyle();
G = load('results/uq_surface_grid.mat'); Gs = load('results/uq_surface_grid_supply.mat');
M = load('results/uq_surface_mc.mat'); U = load('results/uq_analysis.mat'); A = U.A;
col = {S.multi, S.single, S.shell, S.multi, S.single}; sty = {'-','-','-','--','--'};
nm = {'multirate, target','single rate, target','nested shells, target','multirate, supply','single rate, supply'};
Yall = cat(3, G.Y, Gs.Ys);

f = figure('visible','off','units','inches','position',[0 0 S.width 4.9],'color','w','PaperPositionMode','auto');
pos = {[0.075 0.585 0.40 0.36], [0.575 0.585 0.40 0.36], [0.075 0.095 0.40 0.36], [0.655 0.095 0.32 0.36]};

ax = axes('position', pos{1}); hold on;
io = find(abs(G.omAx - 0.143) < 1e-9); h = gobjects(1,5);
for c = [2 3 1 5 4]
  h(c) = plot(G.lamAx, Yall(:,io,c), sty{c}, 'color', col{c}, 'linewidth', S.lw);
end
set(ax, 'xscale','log', 'xlim',[G.lamAx(1) G.lamAx(end)], 'ylim',[0 0.92], 'xtick',10.^(-2:1:2)); S.ax(ax);
xlabel('interporosity number \Lambda'); ylabel('recovery at 3.5 pore volumes');
lg = legend(h, nm, 'location','northwest', 'fontsize',6.2); legend boxoff; set(lg, 'ItemTokenSize', [16 8]);
panelTag('(a)');

ax = axes('position', pos{2}); hold on;
plot([0 0.92], [0 0.92], '-', 'color', [0.7 0.7 0.7], 'linewidth', 0.5);
cl = @(v, a) min(max(v, min(a)), max(a));
h = gobjects(1,3); k = 0;
for c = [2 1 4]
  F = griddedInterpolant({log10(G.lamAx), log(G.omAx)}, Yall(:,:,c), 'makima', 'nearest');
  if c <= 3, n = M.nRun(c); y = M.Ymc(1:n,c); else, n = numel(Gs.Ysmc); y = Gs.Ysmc(:); end
  k = k + 1;
  if c == 4, mk = 's'; fc = 'w'; ms = 2.6; else, mk = '.'; fc = col{c}; ms = 5; end
  h(k) = plot(y, F(log10(cl(M.Lam(1:n), G.lamAx)), log(cl(M.Om(1:n), G.omAx))), mk, 'color', col{c}, 'markerfacecolor', fc, 'markersize', ms);
end
set(ax, 'xlim',[0 0.92], 'ylim',[0 0.92]); S.ax(ax); axis square;
xlabel('recovery, simulated directly'); ylabel('recovery, interpolated');
lg = legend(h, nm([2 1 4]), 'location','northwest', 'fontsize',6.2); legend boxoff; set(lg, 'ItemTokenSize', [10 8]);
panelTag('(b)');

ax = axes('position', pos{3}); hold on;
p = linspace(0.001, 0.999, 999); h = gobjects(1,5);
for c = [2 3 1 5 4]
  h(c) = plot(A.cdf7(:,c), p, sty{c}, 'color', col{c}, 'linewidth', S.lw);
end
set(ax, 'ylim',[0 1], 'xlim',[0 0.92]); S.ax(ax);
xlabel('recovery at 3.5 pore volumes'); ylabel('cumulative probability');
panelTag('(c)');

ax = axes('position', pos{4}); hold on;
V = [A.S7(:), A.S7supply(:); 1 - sum(A.S7), 1 - sum(A.S7supply)];
lab = [A.names7(:); {'interactions'}];
[~, o] = sort(V(:,1), 'ascend');
bh = barh(V(o,:), 0.8);
set(bh(1), 'facecolor', S.multi, 'edgecolor','none');
set(bh(2), 'facecolor', 'w', 'edgecolor', S.multi, 'linewidth', 0.9);
set(ax, 'ytick',1:numel(lab), 'yticklabel', lab(o), 'xlim',[0 1]); S.ax(ax);
xlabel('first-order share of the variance');
lg = legend(bh, {'multirate, target','multirate, supply'}, 'location','southeast', 'fontsize',6.2); legend boxoff;
set(lg, 'ItemTokenSize', [10 8]);
panelTag('(d)');
figSave(f, 'figUQ');
end
