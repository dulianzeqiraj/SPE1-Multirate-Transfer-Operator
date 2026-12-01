function figuresField3D()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% Figure 4 (SPE style): 3D black-oil single-rate forecast spread.
% (a) oil rate, (b) water cut, (c) recovery, each for assumed fracture
% spacings L = 3, 8 and 20 m under the classical single-rate Kazemi closure.
% Data: results/res_field3d.mat (run_field3d). Figure style:
% Arial, "Quantity, unit" labels, no in-plot titles, panel tags,
% grayscale-safe line styles, 600 dpi.
% Make the package self-locating: resolve the package root from this file's
% own location, add the code folders to the path, and ensure the output
% folders exist, so the script runs from any current directory.
pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
if ~exist('figures','dir'), mkdir('figures'); end
if exist('OCTAVE_VERSION','builtin'), graphics_toolkit('gnuplot'); end
S=load('results/res_field3d.mat'); R=S.R;
cBlue=[46 84 150]/255; cOrange=[217 123 43]/255; cGreen=[47 158 95]/255;
cols={cBlue,cOrange,cGreen}; ls={'-','--','-.'};
leg=arrayfun(@(L) sprintf('L = %d m',L), R.blocks,'uni',0);

f=figure('visible','off','units','inches','position',[0 0 7.2 2.4],'color','w','PaperPositionMode','auto');
% -- (a) oil rate --
subplot(1,3,1); hold on;
for b=1:numel(R.RES)
  plot(R.RES(b).t, R.RES(b).qO, ls{b},'color',cols{b},'linewidth',1.5);
end
xlabel('Time, days'); ylabel('Oil rate, m^3/d');
lg=legend(leg,'location','southwest','box','off'); try, set(lg,'ItemTokenSize',[14 8]); catch, end
grid on; box on;
set(gca,'fontname','Arial','fontsize',8,'gridalpha',0.15);
panelTag('(a)');
% -- (b) water cut --
subplot(1,3,2); hold on;
for b=1:numel(R.RES)
  plot(R.RES(b).t, R.RES(b).wcut, ls{b},'color',cols{b},'linewidth',1.5);
end
xlabel('Time, days'); ylabel('Water cut, fraction');
% same series as panel (a): one legend serves the figure
grid on; box on; ylim([0 1]);
set(gca,'fontname','Arial','fontsize',8,'gridalpha',0.15);
panelTag('(b)');
% -- (c) recovery --
subplot(1,3,3); hold on;
for b=1:numel(R.RES)
  plot(R.RES(b).t, R.RES(b).rec, ls{b},'color',cols{b},'linewidth',1.5);
end
xlabel('Time, days'); ylabel('Recovery, fraction of oil in place');
% same series as panel (a): one legend serves the figure
grid on; box on;
set(gca,'fontname','Arial','fontsize',8,'gridalpha',0.15);
panelTag('(c)');
print(f,'-dpng','-r600','figures/figField3D.png'); close(f);
fprintf('Figure: figField3D.png (600 dpi)\n');
end
