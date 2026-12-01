function figuresMINC()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% Figure 5 (SPE style): MINC field production, learned multirate operator
% against the classical single-rate closure on the identical field.
% (a) oil rate, (b) water cut, (c) cumulative recovery.
% Data: results/res_minc.mat (run_minc_field). Figure style:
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
% The curves are drawn from the 600-step output of run_minc_fine when it is
% present: one step of the 60-step grid is 0.058 pore volumes, which is too
% coarse to show the breakthrough the text quotes. The recovery is the same.
if exist('results/res_minc_fine.mat','file'), S=load('results/res_minc_fine.mat');
else, S=load('results/res_minc.mat'); end
R=S.R;
cBlue=[46 84 150]/255; cOrange=[217 123 43]/255;
td=R.MU.t/86400;                    % s -> days
leg={'Learned multirate (MINC)','Single-rate (Kazemi)'};

f=figure('visible','off','units','inches','position',[0 0 7.2 2.4],'color','w','PaperPositionMode','auto');
% -- (a) oil rate --
subplot(1,3,1); hold on;
plot(td, R.MU.qO*86400,'-','color',cBlue,'linewidth',1.5);
plot(td, R.SR.qO*86400,'--','color',cOrange,'linewidth',1.5);
xlabel('Time, days'); ylabel('Oil rate, m^3/d');
lg=legend(leg,'location','northeast','box','off'); try, set(lg,'ItemTokenSize',[14 8]); catch, end
grid on; box on;
set(gca,'fontname','Arial','fontsize',8,'gridalpha',0.15);
panelTag('(a)');
% -- (b) water cut --
subplot(1,3,2); hold on;
plot(td, R.MU.wc,'-','color',cBlue,'linewidth',1.5);
plot(td, R.SR.wc,'--','color',cOrange,'linewidth',1.5);
xlabel('Time, days'); ylabel('Water cut, fraction');
% same series as panel (a): one legend serves the figure
grid on; box on; ylim([0 1]);
set(gca,'fontname','Arial','fontsize',8,'gridalpha',0.15);
panelTag('(b)');
% -- (c) cumulative recovery --
subplot(1,3,3); hold on;
plot(td, R.MU.rec,'-','color',cBlue,'linewidth',1.5);
plot(td, R.SR.rec,'--','color',cOrange,'linewidth',1.5);
xlabel('Time, days'); ylabel('Recovery, fraction of oil in place');
% same series as panel (a): one legend serves the figure
grid on; box on;
set(gca,'fontname','Arial','fontsize',8,'gridalpha',0.15);
panelTag('(c)');
print(f,'-dpng','-r600','figures/figMINC_field.png'); close(f);
fprintf('Figure: figMINC_field.png (600 dpi)\n');
end
