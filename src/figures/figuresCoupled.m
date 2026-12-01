function figuresCoupled()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% Figure 7 of the article: the sector coupled to geomechanics.
%   (a) effective normal stress on the fractures at the end of the run, top layer
%   (b) mean pressure, and mean, smallest and largest effective normal stress
%   (c) recovery relative to the run with stress-blind properties, for each
%       stress effect alone and for all three together
%   (d) convergence of the fixed-stress iteration within selected time steps
%
% Needs results/res_sector_coupled_main.mat.

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
S = figStyle();
L = load('results/res_sector_coupled_main.mat'); C = L.C;
o = C(1).o; nx = 20; ny = 20;

f = figure('visible','off','units','inches','position',[0 0 S.width 4.9],'color','w','PaperPositionMode','auto');
pos = {[0.075 0.585 0.36 0.36], [0.585 0.585 0.33 0.36], [0.075 0.095 0.40 0.36], [0.575 0.095 0.40 0.36]};

ax = axes('position', pos{1});
sg = reshape(o.sigN(1:nx*ny), nx, ny).';
imagesc((0.5:nx)*300/nx, (0.5:ny)*300/ny, sg); axis xy; axis equal tight;
colormap(ax, S.map(64)); cb = colorbar; set(cb, 'fontname','Arial', 'fontsize',7);
ylabel(cb, 'effective normal stress [MPa]', 'fontname','Arial', 'fontsize',7.5);
S.ax(ax); set(ax, 'box','on');
xlabel('x [m]'); ylabel('y [m]');
text(8, 12, 'I', 'fontname','Arial', 'fontsize',8, 'fontweight','bold', 'color','w');
text(280, 288, 'P', 'fontname','Arial', 'fontsize',8, 'fontweight','bold', 'color','w');
panelTag('(a)');

ax = axes('position', pos{2}); hold on;
yyaxis left
plot(o.t, o.pAvg, '-', 'color', S.single, 'linewidth', S.lw);
ylabel('mean pressure [bar]'); set(ax, 'ycolor', S.single);
yyaxis right
plot(o.t, o.sigStat(:,1), '-', 'color', S.kazemi, 'linewidth', S.lw);
plot(o.t, o.sigStat(:,2), ':', 'color', S.kazemi, 'linewidth', 1.0);
plot(o.t, o.sigStat(:,3), ':', 'color', S.kazemi, 'linewidth', 1.0);
ylabel('effective normal stress [MPa]'); set(ax, 'ycolor', S.kazemi);
set(ax, 'fontname','Arial', 'fontsize',8, 'box','on', 'tickdir','out', 'linewidth',0.6, 'xlim',[0 o.t(end)]);
xlabel('time [days]');
panelTag('(b)');

ax = axes('position', pos{3}); hold on;
ref = C(2).o;                                    % stress-blind properties
idx = [3 4 5 1]; col = {[0.254 0.265 0.530], S.shell, S.kazemi, S.multi};
nm = {'fracture permeability only','fracture pore volume only','transfer rates only','all three'};
sty = {'-','-','-','-'}; h = gobjects(1,4);
for k = 1:4
  d = C(idx(k)).o;
  h(k) = plot(d.t, 100*(d.rec - ref.rec), sty{k}, 'color', col{k}, 'linewidth', S.lw);
end
plot([0 o.t(end)], [0 0], '-', 'color', [0.7 0.7 0.7], 'linewidth', 0.5);
set(ax, 'xlim',[0 o.t(end)]); S.ax(ax);
xlabel('time [days]'); ylabel('recovery minus stress-blind run [points]');
lg = legend(h, nm, 'location','best', 'fontsize',6.5); legend boxoff; set(lg, 'ItemTokenSize', [14 8]);
panelTag('(c)');

ax = axes('position', pos{4}); hold on;
ns = numel(o.fsErr); pick = unique(round(linspace(8, ns, 6)));
cc = S.map(numel(pick)); h = gobjects(1,numel(pick)); nm = cell(1,numel(pick));
for k = 1:numel(pick)
  e = o.fsErr{pick(k)}; e = e(2:end)/1e5;         % change of the matrix pressure between iterations [bar]
  h(k) = plot(2:numel(e)+1, e, 'o-', 'color', cc(k,:), 'markerfacecolor', cc(k,:), 'markersize', 2.8, 'linewidth', 1.0);
  nm{k} = sprintf('day %.0f', o.t(pick(k)));
end
set(ax, 'yscale','log'); S.ax(ax);
xlabel('fixed-stress iteration'); ylabel('largest pressure change [bar]');
lg = legend(h, nm, 'location','northeast', 'fontsize',6.5); legend boxoff; set(lg, 'ItemTokenSize', [12 8]);
panelTag('(d)');
figSave(f, 'figCoupled');
% numbers quoted in the text
rise = o.sigStat(:,1) - 10; i90 = find(rise >= 0.9*rise(end), 1); i50 = find(rise >= 0.5*rise(end), 1);
fprintf('mean effective normal stress: %.2f MPa after the first step, %.2f at the end; half of the rise by day %.0f, nine tenths by day %.0f\n', ...
        o.sigStat(1,1), o.sigStat(end,1), o.t(i50), o.t(i90));
fprintf('mean pressure: %.1f bar at day %.0f, %.1f at day %.0f, %.1f at the end\n', o.pAvg(i50), o.t(i50), o.pAvg(i90), o.t(i90), o.pAvg(end));
fprintf('aperture ratio to the initial state at the end: %.3f to %.3f (mean %.3f); fracture permeability ratio %.3f; rate factor %.3f\n', ...
        min(o.aperRatio), max(o.aperRatio), mean(o.aperRatio), mean(o.aperRatio.^3), mean(exp(-0.03*(o.sigN - 10))));
fprintf('fixed-stress iterations per step: mean %.1f, largest %d; steps %d\n', mean(o.fsIts), max(o.fsIts), numel(o.fsIts));
end
