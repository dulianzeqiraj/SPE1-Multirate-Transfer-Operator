function figuresCalibration()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% Figure 2 of the article: the resolved imbibition curve in dimensionless
% time, the three closures calibrated on it, their residuals and the
% calibrated spectrum.
%
% The Kazemi curve has nothing fitted (kazemiResponse).
%
% Needs results/res_fit.mat, res_minc_shells_fit.mat and res_validation_kazemi.mat.

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
S = figStyle();
F = load('results/res_fit.mat'); O = F.O;
H = load('results/res_minc_shells_fit.mat'); i7 = find([H.OUT.J] == 7, 1);
tD = O.tD; rho = O.rho; sh = H.OUT(i7).fit;
Kk = load('results/res_validation_kazemi.mat'); kz = Kk.K.cal.y;

f = figure('visible','off','units','inches','position',[0 0 S.width 2.35],'color','w','PaperPositionMode','auto');
ax = axes('position',[0.065 0.19 0.26 0.70]); hold on;
is = round(linspace(1, numel(tD), 46));
plot(tD, O.rhoS, '-', 'color', S.single, 'linewidth', S.lw);
plot(tD, sh, '-', 'color', S.shell, 'linewidth', S.lw);
plot(tD, kz, ':', 'color', S.kazemi, 'linewidth', S.lw + 0.2);
plot(tD, O.rhoM, '-', 'color', S.multi, 'linewidth', S.lw);
plot(tD(is), rho(is), 'o', 'color', S.ref, 'markersize', 2.6, 'linewidth', 0.5);
set(ax, 'xscale','log', 'xlim',[1e-4 1e3], 'ylim',[0 1.02], 'xtick',10.^(-4:2:2)); S.ax(ax);
xlabel('dimensionless time t / t_c'); ylabel('uptake, fraction of equilibrium');
lg = legend({'single rate','nested shells','Kazemi','multirate','resolved'}, 'location','northwest', 'fontsize',7); legend boxoff;
set(lg, 'ItemTokenSize', [14 8]);
panelTag('(a)');

ax = axes('position',[0.405 0.19 0.26 0.70]); hold on;
plot(tD, O.rhoS - rho, '-', 'color', S.single, 'linewidth', S.lw);
plot(tD, sh - rho, '-', 'color', S.shell, 'linewidth', S.lw);
plot(tD, kz - rho, ':', 'color', S.kazemi, 'linewidth', S.lw + 0.2);
plot(tD, O.rhoM - rho, '-', 'color', S.multi, 'linewidth', S.lw);
plot([1e-5 1e4], [0 0], '-', 'color', S.grey, 'linewidth', 0.5);
set(ax, 'xscale','log', 'xlim',[1e-4 1e3], 'xtick',10.^(-4:2:2)); S.ax(ax);
xlabel('dimensionless time t / t_c'); ylabel('closure minus resolved');
panelTag('(b)');

ax = axes('position',[0.74 0.19 0.235 0.70]); hold on;
for k = 1:numel(O.al)
  plot([O.al(k) O.al(k)], [0 O.b(k)], '-', 'color', S.multi, 'linewidth', 1.6);
end
plot(O.al, O.b, 'o', 'color', S.multi, 'markerfacecolor', S.multi, 'markersize', 3);
yl = [0 1.25*max(O.b)];
plot([O.ab O.ab], yl, '--', 'color', S.single, 'linewidth', 1.0);
set(ax, 'xscale','log', 'xlim',[1e-4 1e4], 'ylim', yl, 'xtick',10.^(-4:2:4)); S.ax(ax);
xlabel('rate \alpha_k t_c'); ylabel('weight b_k');
text(O.ab*1.5, 0.93*yl(2), 'single rate', 'fontname','Arial', 'fontsize',7, 'color', S.single);
panelTag('(c)');
figSave(f, 'figCalibration');
end
