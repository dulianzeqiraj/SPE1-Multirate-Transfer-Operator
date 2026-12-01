function figuresSector3D()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% Figure 6 of the article: the closures on the three-dimensional sector.
%   (a) recovery against time at a spacing of 8 m
%   (b) recovery after 2200 days against the spacing
%   (c) heterogeneous sectors: the difference from the multirate closure of
%       the same form, one point per realization, against the multirate
%       recovery; the homogeneous sector at the median spacing is marked
%
% Solid lines and filled markers are the target form, dashed lines and open
% markers the supply form and the Kazemi closure.
%
% Needs results/res_sector3d_closures.mat, res_sector3d_hetero.mat,
% res_sector3d_kazemi.mat and res_supply_sector.mat.

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
S = figStyle();
C = load('results/res_sector3d_closures.mat'); R = C.R;
Hh = load('results/res_sector3d_hetero.mat'); H = Hh.H;
Kz = load('results/res_sector3d_kazemi.mat'); KZ = Kz.KZ; HK = Kz.HK;
Su = load('results/res_supply_sector.mat'); Sc = Su.Sc; Hs = Su.Hs;
sr = R(strcmp({R.closure},'singlerate')); mu = R(strcmp({R.closure},'multirate'));

f = figure('visible','off','units','inches','position',[0 0 S.width 2.45],'color','w','PaperPositionMode','auto');
ax = axes('position',[0.065 0.185 0.255 0.70]); hold on;
i8 = find([mu.L] == 8); j8 = find([Sc.L] == 8); k8 = find([KZ.L] == 8);
h = gobjects(1,5);
h(1) = plot(sr(i8).t, sr(i8).recT, '-', 'color', S.single, 'linewidth', S.lw);
h(2) = plot(mu(i8).t, mu(i8).recT, '-', 'color', S.multi, 'linewidth', S.lw);
h(3) = plot(Sc(j8).t, Sc(j8).recTS, '--', 'color', S.single, 'linewidth', S.lw);
h(4) = plot(Sc(j8).t, Sc(j8).recTM, '--', 'color', S.multi, 'linewidth', S.lw);
h(5) = plot(KZ(k8).t, KZ(k8).recT, ':', 'color', S.kazemi, 'linewidth', S.lw + 0.2);
set(ax, 'xlim',[0 2200], 'ylim',[0 0.98]); S.ax(ax);
xlabel('time [days]'); ylabel('recovery, fraction of oil in place');
lg = legend(h, {'single rate, target','multirate, target','single rate, supply','multirate, supply','Kazemi'}, 'location','northwest', 'fontsize',6.2);
legend boxoff; set(lg, 'ItemTokenSize', [16 8]);
panelTag('(a)');

ax = axes('position',[0.405 0.185 0.245 0.70]); hold on;
plot([sr.L], [sr.rec], 'o-', 'color', S.single, 'markerfacecolor', S.single, 'markersize', 3, 'linewidth', S.lw);
plot([mu.L], [mu.rec], 'o-', 'color', S.multi, 'markerfacecolor', S.multi, 'markersize', 3, 'linewidth', S.lw);
plot([Sc.L], [Sc.recS], 's--', 'color', S.single, 'markerfacecolor', 'w', 'markersize', 3.5, 'linewidth', S.lw);
plot([Sc.L], [Sc.recM], 's--', 'color', S.multi, 'markerfacecolor', 'w', 'markersize', 3.5, 'linewidth', S.lw);
plot([KZ.L], [KZ.rec], 'd:', 'color', S.kazemi, 'markerfacecolor', S.kazemi, 'markersize', 3, 'linewidth', S.lw);
set(ax, 'xscale','log', 'xlim',[2.4 25], 'xtick',[3 8 20], 'ylim',[0.1 0.8]); S.ax(ax);
xlabel('fracture spacing [m]'); ylabel('recovery after 2200 days');
panelTag('(b)');

ax = axes('position',[0.745 0.185 0.245 0.70]); hold on;
plot([0.2 0.75], [0 0], '-', 'color', [0.7 0.7 0.7], 'linewidth', 0.5);
h1 = plot([H.recM], 100*([H.recS] - [H.recM]), 'o', 'color', S.single, 'markerfacecolor', S.single, 'markersize', 3);
h2 = plot([Hs.recM], 100*([Hs.recS] - [Hs.recM]), 's', 'color', S.single, 'markerfacecolor', 'w', 'markersize', 3.5);
h3 = plot([Hs.recM], 100*([HK.recK] - [Hs.recM]), 'd', 'color', S.kazemi, 'markerfacecolor', S.kazemi, 'markersize', 3);
plot(Hh.oM.recovery, 100*(Hh.oS.recovery - Hh.oM.recovery), 'p', 'color', 'k', 'markerfacecolor', S.single, 'markersize', 7);
plot(Sc(j8).recM, 100*(Sc(j8).recS - Sc(j8).recM), 'p', 'color', 'k', 'markerfacecolor', 'w', 'markersize', 7);
plot(Sc(j8).recM, 100*(KZ(k8).rec - Sc(j8).recM), 'p', 'color', 'k', 'markerfacecolor', S.kazemi, 'markersize', 7);
S.ax(ax); xl = [min([H.recM]) - 0.03, max([Hs.recM Sc(j8).recM]) + 0.03]; set(ax, 'xlim', xl);
xlabel('multirate recovery, same form'); ylabel('closure minus multirate [points]');
lg = legend([h1 h2 h3], {'single rate, target','single rate, supply','Kazemi'}, 'location','best', 'fontsize',6.2); legend boxoff;
set(lg, 'ItemTokenSize', [8 8]);
panelTag('(c)');
figSave(f, 'figSector3D');
end
