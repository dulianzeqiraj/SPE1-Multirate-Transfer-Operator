function figuresValidation()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% Figure 3 of the article: the frozen kernel against resolved cases it was
% not calibrated on.
%   (a) rock and fluid cases in the dimensionless time of each case
%   (b) the same with the time of each case multiplied by its factor kappa
%   (c) a water level rising over 3 capillary times in a block 16 m tall:
%       resolved response and the two forms of the kernel, no parameter fitted
%   (d) fracture band with no capillary pressure in the fracture: resolved
%       response, the two forms and the Kazemi closure, no parameter fitted
%
% Needs results/res_fit.mat and results/res_validation_*.mat.

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
S = figStyle();
F = load('results/res_fit.mat'); O = F.O;
R = load('results/res_validation_rock.mat'); A = R.A;
Fo = load('results/res_validation_forcing.mat'); Fz = Fo.Fz;

% groups of the rock and fluid cases, by what was changed
grp = zeros(1,numel(A));
for i = 1:numel(A)
  n = A(i).name;
  if contains(n,'viscosity') || contains(n,'water 0.5'), grp(i) = 2;
  elseif contains(n,'Corey'), grp(i) = 3;
  elseif contains(n,'power'), grp(i) = 4;
  elseif contains(n,'mixed'), grp(i) = 5;
  else, grp(i) = 1;
  end
end
gc = [S.grey; 0.254 0.265 0.530; S.multi; S.shell; S.kazemi];
gn = {'k, \phi, P_e, end points','viscosities','Corey exponents','capillary shape','mixed-wet'};

f = figure('visible','off','units','inches','position',[0 0 S.width 4.9],'color','w','PaperPositionMode','auto');
pos = {[0.075 0.585 0.40 0.36], [0.575 0.585 0.40 0.36], [0.075 0.095 0.40 0.36], [0.575 0.095 0.40 0.36]};

for pass = 1:2
  ax = axes('position', pos{pass}); hold on;
  h = gobjects(1,5);
  for i = 1:numel(A)
    x = A(i).tD; if pass == 2, x = x*A(i).m.kappa; end
    h(grp(i)) = plot(x, A(i).rho, '-', 'color', gc(grp(i),:), 'linewidth', 0.9);
  end
  hk = plot(O.tD, O.rhoM, 'k--', 'linewidth', 1.1);
  set(ax, 'xscale','log', 'xlim',[1e-3 1e3], 'ylim',[0 1.02], 'xtick',10.^(-3:2:3)); S.ax(ax);
  ylabel('uptake, fraction of equilibrium');
  if pass == 1
    xlabel('t / t_c'); panelTag('(a)');
    lg = legend([h hk], [gn {'calibrated kernel'}], 'location','northwest', 'fontsize',6.5); legend boxoff;
    set(lg, 'ItemTokenSize', [12 8]);
  else
    xlabel('\kappa t / t_c'); panelTag('(b)');
  end
end

% (c) a rising water level, the segregated limit
Ff = load('results/res_forcing_forms.mat'); G = Ff.G;
ic = find(strcmp({Fz.name}, 'rise 3 t_c, height 16 m, dry face oil'), 1);
ax = axes('position', pos{3}); hold on;
is = round(linspace(1, numel(Fz(ic).tD), 40));
h0 = plot(Fz(ic).tD, Fz(ic).u, '-', 'color', [0.7 0.7 0.7], 'linewidth', 0.8);
h2 = plot(Fz(ic).tD, G.level(ic).yT, '-', 'color', S.multi, 'linewidth', S.lw);
h3 = plot(Fz(ic).tD, G.level(ic).yS, '--', 'color', S.multi, 'linewidth', S.lw);
h1 = plot(Fz(ic).tD(is), Fz(ic).rho(is), 'o', 'color', S.ref, 'markersize', 2.6, 'linewidth', 0.5);
set(ax, 'xscale','log', 'xlim',[0.05 300], 'ylim',[0 1.02], 'xtick',10.^(-1:2)); S.ax(ax);
xlabel('t / t_c'); ylabel('normalized saturation');
lg = legend([h0 h1 h2 h3], {'immersed fraction','resolved matrix','kernel, target form','kernel, supply form'}, 'location','southeast', 'fontsize',6.5);
legend boxoff; set(lg, 'ItemTokenSize', [14 8]);
panelTag('(c)');

% (d) the fracture band with no capillary pressure in the fracture, the dispersed limit
Zz = load('results/res_validation_dfm_zero.mat'); Z = Zz.Z;
Kk = load('results/res_validation_kazemi.mat'); K = Kk.K;
iz = find(strcmp({Z.name}, 'fracture without capillarity'), 1);
ik = find(strcmp({K.dfm.name}, 'fracture without capillarity'), 1);
ax = axes('position', pos{4}); hold on;
is = round(linspace(1, numel(Z(iz).tD), 40));
h0 = plot(Z(iz).tD, Z(iz).u, '-', 'color', [0.7 0.7 0.7], 'linewidth', 0.8);
h2 = plot(Z(iz).tD, G.bandZero(iz).yT, '-', 'color', S.multi, 'linewidth', S.lw);
h3 = plot(Z(iz).tD, G.bandZero(iz).yS, '--', 'color', S.multi, 'linewidth', S.lw);
h4 = plot(Z(iz).tD, K.dfm(ik).yK, ':', 'color', S.kazemi, 'linewidth', S.lw + 0.2);
h1 = plot(Z(iz).tD(is), Z(iz).rho(is), 'o', 'color', S.ref, 'markersize', 2.6, 'linewidth', 0.5);
set(ax, 'xscale','log', 'xlim',[0.01 60], 'ylim',[0 1.02], 'xtick',10.^(-2:1)); S.ax(ax);
xlabel('t / t_c'); ylabel('normalized saturation');
lg = legend([h0 h1 h2 h3 h4], {'fracture saturation','resolved matrix','kernel, target form','kernel, supply form','Kazemi'}, 'location','northwest', 'fontsize',6.5);
legend boxoff; set(lg, 'ItemTokenSize', [14 8]);
panelTag('(d)');
figSave(f, 'figValidation');
end
