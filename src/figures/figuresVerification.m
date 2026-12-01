function figuresVerification()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% Figure 4 of the article: numerical verification on the slab sector.
%   (a) sequential solver: recovery of the two closures and the gap between
%       them against the areal grid, as the difference from the finest grid
%   (b) fully implicit model minus sequential solver on the 21 x 21 grid,
%       against the time step and against the compressibility
%   (c) water created by the transfer update, explicit against implicit
%
% Needs results/res_seq_convergence.mat, res_fi_slab_dt.mat,
% res_fi_slab_comp.mat and res_mass_balance.mat.

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
S = figStyle();
Q = load('results/res_seq_convergence.mat'); C = Q.C(strcmp({Q.C.part},'b'));
A = load('results/res_fi_slab_dt.mat'); A = A.A;
B = load('results/res_fi_slab_comp.mat'); B = B.Cc;
M = load('results/res_mass_balance.mat'); R = M.R;

n = unique([C.n]); mu = zeros(size(n)); sr = mu;
for i = 1:numel(n)
  mu(i) = C([C.n] == n(i) & strcmp({C.mode},'multirate')).rec;
  sr(i) = C([C.n] == n(i) & strcmp({C.mode},'singlerate')).rec;
end
gap = 100*(sr - mu);

f = figure('visible','off','units','inches','position',[0 0 S.width 2.35],'color','w','PaperPositionMode','auto');
ax = axes('position',[0.07 0.19 0.25 0.70]); hold on;
h1 = plot(n, 100*(sr - sr(end)), 'o-', 'color', S.single, 'markerfacecolor', S.single, 'markersize', 3.5, 'linewidth', S.lw);
h2 = plot(n, 100*(mu - mu(end)), 'o-', 'color', S.multi, 'markerfacecolor', S.multi, 'markersize', 3.5, 'linewidth', S.lw);
h3 = plot(n, gap - gap(end), 's--', 'color', [0.2 0.2 0.2], 'markerfacecolor', [0.2 0.2 0.2], 'markersize', 3.5, 'linewidth', 1.0);
set(ax, 'xscale','log', 'xlim',[18 n(end)*1.15], 'xtick', n); S.ax(ax);
xlabel('cells per side'); ylabel('difference from the finest grid [points]');
lg = legend([h1 h2 h3], {'single rate','multirate','gap'}, 'location','southeast', 'fontsize',7); legend boxoff;
set(lg, 'ItemTokenSize', [14 8]);
panelTag('(a)');

% reference of the sequential solver on the same 21 x 21 grid
s21 = sr(n == 21); m21 = mu(n == 21);
ax = axes('position',[0.405 0.19 0.25 0.70]); hold on;
dt = arrayfun(@(a) a.P.dtDay, A);
plot(dt, 100*([A.recS] - s21), 'o-', 'color', S.single, 'markerfacecolor', S.single, 'markersize', 3.5, 'linewidth', S.lw);
plot(dt, 100*([A.recM] - m21), 'o-', 'color', S.multi, 'markerfacecolor', S.multi, 'markersize', 3.5, 'linewidth', S.lw);
cf = [1 0.1 0.01]; b3 = B(1:3);
plot(7.5*[1 1 1].*[1.12 1.25 1.4], 100*([b3.recM] - m21), 'd', 'color', S.multi, 'markersize', 4, 'linewidth', 1.0);
plot(7.5*[1 1 1].*[1.12 1.25 1.4], 100*([b3.recS] - s21), 'd', 'color', S.single, 'markersize', 4, 'linewidth', 1.0);
plot([2 40], [0 0], '-', 'color', [0.7 0.7 0.7], 'linewidth', 0.5);
set(ax, 'xscale','log', 'xlim',[3 36], 'xtick',[3.75 7.5 15 30]); S.ax(ax);
xlabel('time step [days]'); ylabel('fully implicit minus sequential [points]');
text(0.04, 0.07, {'diamonds: compressibility', sprintf('x %g, %g, %g', cf)}, 'units','normalized', 'fontname','Arial', 'fontsize',6.5);
panelTag('(b)');

ax = axes('position',[0.745 0.19 0.245 0.70]); hold on;
modes = {'singlerate','shells','multirate'}; col = {S.single, S.shell, S.multi};
for m = 1:3
  e = abs(R(strcmp({R.mode}, modes{m}) & strcmp({R.scheme},'explicit')).mb);
  i = abs(R(strcmp({R.mode}, modes{m}) & strcmp({R.scheme},'implicit')).mb);
  bar(m - 0.19, e, 0.34, 'facecolor', col{m}, 'edgecolor', 'none');
  bar(m + 0.19, max(i, 1e-16), 0.34, 'facecolor', 'w', 'edgecolor', col{m}, 'linewidth', 1.0);
end
set(ax, 'yscale','log', 'ylim',[1e-16 1e6], 'ytick',10.^(-16:4:0), 'xlim',[0.4 3.6], 'xtick',1:3, ...
        'xticklabel',{'single','shells','multi'}); S.ax(ax);
ylabel('water created, fraction of pore volume');
text(0.05, 0.93, 'filled: explicit update', 'units','normalized', 'fontname','Arial', 'fontsize',6.5);
text(0.05, 0.85, 'open: implicit update', 'units','normalized', 'fontname','Arial', 'fontsize',6.5);
panelTag('(c)');
figSave(f, 'figVerification');
end
