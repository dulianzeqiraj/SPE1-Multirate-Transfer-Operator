function figuresStress()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% Figure 1 (SPE style): stress-dependent transfer operator.
% (a) Barton-Bandis closure + cubic-law permeability collapse;
% (b) effective shape factor vs stress per memory scale tau;
% (c) matrix uptake at low vs high stress.
% Figure style: Arial, axis labels as "Quantity, unit", no
% in-plot titles (captions carry the description), panel tags (a)/(b)/(c),
% distinguishable line styles for grayscale, 600 dpi output.
% Make the package self-locating: resolve the package root from this file's
% own location, add the code folders to the path, and ensure the output
% folders exist, so the script runs from any current directory.
pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
if ~exist('figures','dir'), mkdir('figures'); end
if exist('OCTAVE_VERSION','builtin'), graphics_toolkit('gnuplot'); end
S=load('results/res_stress.mat'); R=S.R;
cBlue=[46 84 150]/255; cOrange=[217 123 43]/255; cGreen=[47 158 95]/255; cViolet=[117 55 155]/255;
cols={cBlue,cOrange,cGreen,cViolet}; ls={'-','--','-.',':'};

f=figure('visible','off','units','inches','position',[0 0 7.2 2.4],'color','w','PaperPositionMode','auto');
% -- (a) Barton-Bandis aperture + cubic-law permeability --
subplot(1,3,1); hold on;
plot(R.sig, R.bap/R.b0,'-','color',cBlue,'linewidth',1.5);
plot(R.sig, R.kf_ratio,'--','color',cOrange,'linewidth',1.5);
xlabel('Effective normal stress, MPa'); ylabel('Ratio to unstressed value');
lg=legend({'Aperture b/b_0','Permeability k_f/k_{f0}'},'location','northeast','box','off'); try, set(lg,'ItemTokenSize',[14 8]); catch, end
grid on; box on; ylim([0 1.05]);
set(gca,'fontname','Arial','fontsize',8,'gridalpha',0.15);
panelTag('(a)');
% -- (b) effective shape factor vs stress, per memory scale tau --
subplot(1,3,2); hold on;
for i=1:numel(R.taus)
  plot(R.sgrid, R.sigeff(i,:),['o' ls{i}],'color',cols{i},'linewidth',1.3,'markersize',4,'markerfacecolor',cols{i});
end
xlabel('Effective normal stress, MPa'); ylabel('Effective shape factor \sigma_{eff}, dimensionless');
lg=legend(arrayfun(@(t) sprintf('\\tau = %.2f',t), R.taus,'uni',0),'location','northeast','box','off'); try, set(lg,'ItemTokenSize',[14 8]); catch, end
grid on; box on;
set(gca,'fontname','Arial','fontsize',8,'gridalpha',0.15);
panelTag('(b)');
% -- (c) matrix uptake low vs high stress --
subplot(1,3,3); hold on;
plot(R.s, R.Sm_low,'-','color',cBlue,'linewidth',1.5);
plot(R.s, R.Sm_high,'--','color',cOrange,'linewidth',1.5);
xlabel('Normalized time, dimensionless'); ylabel('Matrix water uptake S_m, fraction');
lg=legend({'Low stress, 5 MPa','High stress, 25 MPa'},'location','southeast','box','off'); try, set(lg,'ItemTokenSize',[14 8]); catch, end
grid on; box on;
set(gca,'fontname','Arial','fontsize',8,'gridalpha',0.15);
panelTag('(c)');
print(f,'-dpng','-r600','figures/figStress_operator.png'); close(f);
fprintf('Figure: figStress_operator.png (600 dpi)\n');
end
