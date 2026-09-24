function figuresDFM()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% Figure 6 (SPE style): independent resolved discrete-fracture validation.
% (a) resolved fracture drive and matrix response from the fine-grid DFM;
% (b) the rolling-origin test: both closures calibrated on the first half of
%     the resolved series and run forward over the second (run_dfm_oos).
% Data: results/res_dfm.mat (run_dfm_reference), results/res_dfm_oos.mat (run_dfm_oos). Figure style:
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
S=load('results/res_dfm.mat'); R=S.R;
cBlue=[46 84 150]/255; cOrange=[217 123 43]/255; cGreen=[47 158 95]/255; cGray=[0.35 0.35 0.35];
td=R.t/86400;                       % s -> days

f=figure('visible','off','units','inches','position',[0 0 6.0 2.6],'color','w','PaperPositionMode','auto');
% -- (a) resolved drive and response --
subplot(1,2,1); hold on;
plot(td, R.swf,'-','color',cBlue,'linewidth',1.5);
plot(td, R.swm,'--','color',cOrange,'linewidth',1.5);
xlabel('Time, days'); ylabel('Water saturation, fraction');
lg=legend({'Fracture cell S_{wf} (drive)','Matrix column mean S_{wm} (response)'},'location','southeast','box','off'); try, set(lg,'ItemTokenSize',[14 8]); catch, end
grid on; box on; ylim([0 1.02]);
set(gca,'fontname','Arial','fontsize',8,'gridalpha',0.15);
panelTag('(a)');
% -- (b) the rolling-origin test --
% Both closures are calibrated on the first half of the resolved series only and
% then run forward over the second half, which they have not seen. The in-sample
% fits on the whole series are quoted in the text; what the panel shows is the
% prediction, because that is the evidence the article rests on.
subplot(1,2,2); hold on;
O = load('results/res_dfm_oos.mat'); X = O.X;
tdo = X.t(:)/86400; tSplit = 0.5*(tdo(X.nFit) + tdo(X.nFit+1));
yl = [0.2 1.0];
patch([0 tSplit tSplit 0], [yl(1) yl(1) yl(2) yl(2)], [0.93 0.93 0.93], 'edgecolor','none');
plot([tSplit tSplit], yl, ':', 'color', cGray, 'linewidth', 1.0);
h1 = plot(tdo, X.y,'o','color',cGray,'markersize',3.5,'markerfacecolor',[0.75 0.75 0.75]);
h2 = plot(tdo, X.pA,'-','color',cGreen,'linewidth',1.6);
h3 = plot(tdo, X.pB,'--','color',cOrange,'linewidth',1.4);
text(tSplit*0.5, 0.965, 'calibration', 'fontname','Arial','fontsize',7, ...
     'horizontalalignment','center','color',[0.3 0.3 0.3]);
text(tSplit + 0.5*(max(tdo)-tSplit), 0.965, 'prediction', 'fontname','Arial','fontsize',7, ...
     'horizontalalignment','center','color',[0.3 0.3 0.3]);
xlabel('Time, days'); ylabel('Matrix water uptake, fraction');
grid on; box on; ylim(yl); xlim([0 max(tdo)]);
set(gca,'fontname','Arial','fontsize',8,'gridalpha',0.15,'layer','top');
lg=legend([h1 h2 h3],{'Resolved DFM (truth)','Multirate, calibrated on first half', ...
          'Single-rate, calibrated on first half'},'location','southeast','box','off','fontsize',7);
try, set(lg,'ItemTokenSize',[12 8]); catch, end
panelTag('(b)');
print(f,'-dpng','-r600','figures/figDFM_reference.png'); close(f);
fprintf('Figure: figDFM_reference.png (600 dpi)\n');
end
