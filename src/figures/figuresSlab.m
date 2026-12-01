function figuresSlab()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% Figure 5 of the article: the closures on the slab sector.
%   (a) recovery at 3.5 pore volumes injected against the fracture spacing:
%       solid lines the target form (single rate, nested shells, multirate),
%       dashed lines the supply form (single rate, multirate) and the Kazemi
%       closure
%   (b) water cut against pore volumes injected at a spacing of 3 m
%   (c) the same at 20 m
%
% Needs results/res_slab_deploy.mat, res_supply_slab.mat and
% res_fi_slab_closures.mat.

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
S = figStyle();
L = load('results/res_slab_deploy.mat'); D = L.D;
U = load('results/res_supply_slab.mat'); A = U.A;
K = load('results/res_fi_slab_closures.mat'); Cl = K.Cl;
modes = {'singlerate','shells','multirate'}; col = {S.single, S.shell, S.multi};

f = figure('visible','off','units','inches','position',[0 0 S.width 2.45],'color','w','PaperPositionMode','auto');
ax = axes('position',[0.065 0.185 0.255 0.70]); hold on;
h = gobjects(1,6);
for m = 1:3
  sel = D(strcmp({D.mode}, modes{m}));
  [Ls, o] = sort([sel.L]); r = [sel.rec]; r = r(o);
  h(m) = plot(Ls, r, 'o-', 'color', col{m}, 'markerfacecolor', col{m}, 'markersize', 3, 'linewidth', S.lw);
end
h(4) = plot([A.L], [A.recS], 's--', 'color', S.single, 'markerfacecolor', 'w', 'markersize', 3.5, 'linewidth', S.lw);
h(5) = plot([A.L], [A.recM], 's--', 'color', S.multi, 'markerfacecolor', 'w', 'markersize', 3.5, 'linewidth', S.lw);
h(6) = plot([Cl.L], [Cl.recK], 'd:', 'color', S.kazemi, 'markerfacecolor', S.kazemi, 'markersize', 3, 'linewidth', S.lw);
set(ax, 'xscale','log', 'xlim',[0.8 25], 'xtick',[1 3 8 20], 'ylim',[0.15 0.95]); S.ax(ax);
xlabel('fracture spacing [m]'); ylabel('recovery, fraction of oil in place');
lg = legend(h, {'single rate, target','nested shells, target','multirate, target','single rate, supply','multirate, supply','Kazemi'}, ...
            'location','southwest', 'fontsize',6.2); legend boxoff; set(lg, 'ItemTokenSize', [16 8]);
panelTag('(a)');

Lshow = [3 20]; tags = {'(b)','(c)'}; x0 = [0.405 0.745];
for p = 1:2
  ax = axes('position',[x0(p) 0.185 0.245 0.70]); hold on;
  for m = [1 3]
    d = D(strcmp({D.mode}, modes{m}) & [D.L] == Lshow(p));
    plot(3.5*d.t/d.t(end), d.wc, '-', 'color', col{m}, 'linewidth', S.lw);
  end
  a = A([A.L] == Lshow(p));
  plot(3.5*a.t/a.t(end), a.wcS, '--', 'color', S.single, 'linewidth', S.lw);
  plot(3.5*a.t/a.t(end), a.wcM, '--', 'color', S.multi, 'linewidth', S.lw);
  c = Cl([Cl.L] == Lshow(p));
  plot(3.5*c.t/c.t(end), c.wcK, ':', 'color', S.kazemi, 'linewidth', S.lw + 0.2);
  set(ax, 'xlim',[0 3.5], 'ylim',[0 1]); S.ax(ax);
  xlabel('pore volumes injected'); ylabel('water cut');
  text(0.96, 0.08, sprintf('spacing %d m', Lshow(p)), 'units','normalized', 'fontname','Arial', 'fontsize',7, 'HorizontalAlignment','right');
  panelTag(tags{p});
end
figSave(f, 'figSlab');
end
