function figuresUQ3()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% Replacement for Figure 4 of the submitted version, which plotted the singular
% values of an algebraic tensor and a Monte Carlo histogram of a dimensionless
% uptake. This one carries the three things the rebuilt section 4 claims:
% (a) the rank selection criterion, the tolerance at which the truncation error
%     falls below the interpolation error of the compressed tensor;
% (b) the surrogate against 250 independent field-scale runs it never saw;
% (c) the recovery distribution under the six spacing priors reported in the
%     fracture-network literature, each one contraction of the same surrogate.
%
% Style follows the other figures of the article: 7.2 by 2.4 inches, Arial 8,
% panel tags at 9 bold, axis labels as "Quantity, unit", no in-plot titles,
% 600 dpi.

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('figures','dir'), mkdir('figures'); end

G = load('results/uq3_grid.mat');
M = load('results/uq3_mc.mat');
A = load('results/uq3_analysis.mat'); A = A.A;
Y = G.Ygrid; ax = G.ax; pri = G.pri;
X = M.X; Ymc = M.Ymc; Ymc_sr = M.Ymc_sr;

cBlue = [46 84 150]/255; cOrange = [217 123 43]/255; cGrey = [0.45 0.45 0.45];

f = figure('visible','off','units','inches','position',[0 0 7.2 2.4], ...
           'color','w','PaperPositionMode','auto');

% ---------------- (a) the rank criterion ----------------
% explicit panel positions: panel (c) needs room for a legend beside it
axes('Position',[0.075 0.20 0.225 0.72]);
tol = [A.TT.tol]; err = [A.TT.err]; rms = [A.TT.rms];
loglog(tol, err, 'o-', 'color',cBlue,'linewidth',1.3,'markersize',4,'markerfacecolor',cBlue); hold on;
loglog(tol, rms, 's--','color',cOrange,'linewidth',1.3,'markersize',4,'markerfacecolor',cOrange);
iSel = find(tol == 1e-4, 1);
loglog(tol(iSel), rms(iSel), 'p','color',cOrange,'markersize',11,'markerfacecolor',cOrange);
set(gca,'xdir','reverse');
xlabel('Prescribed tolerance'); ylabel('Error, fraction of oil in place');
lg = legend({'Truncation error','Surrogate error','Selected tolerance'}, ...
            'box','off','fontsize',7);
try, set(lg,'ItemTokenSize',[12 8]); catch, end
% below both curves and well left of the steep drop to the last rank pair,
% where the panel is empty
axp = get(gca,'Position'); lp = get(lg,'Position');
set(lg,'Position',[axp(1)+0.03*axp(3), axp(2)+0.12*axp(4), lp(3), lp(4)]);
for i = 1:numel(tol)
  text(tol(i), err(i)*6, sprintf('(%d,%d)', A.TT(i).ranks(1), A.TT(i).ranks(2)), ...
       'fontname','Arial','fontsize',6,'color',cBlue,'horizontalalignment','center');
end
grid on; box on; ylim([1e-16 1e0]); xlim([1e-9 1e0]);
set(gca,'fontname','Arial','fontsize',8,'gridalpha',0.15);
panelTag('(a)');

% ---------------- (b) surrogate against held-out field runs ----------------
axes('Position',[0.385 0.20 0.225 0.72]);
ys = ttEval(A.TT(iSel).G, ax, X);
resid = ys - Ymc;
r = A.TT(iSel).rms;
% scaled to thousandths, so that no automatic axis multiplier is drawn over the
% panel label in the top left corner
plot([min(Ymc) max(Ymc)], [0 0], '-', 'color',cGrey,'linewidth',1.0); hold on;
plot([min(Ymc) max(Ymc)], [r r]*1e3, '--','color',cOrange,'linewidth',1.0);
plot([min(Ymc) max(Ymc)], [-r -r]*1e3,'--','color',cOrange,'linewidth',1.0);
plot(Ymc, resid*1e3, 'o','color',cBlue,'markersize',3,'markerfacecolor',cBlue);
xlabel('Field-scale run, fraction of oil in place');
ylabel('Surrogate minus run, thousandths');
lg = legend({'Zero','Root-mean-square error'},'location','southwest','box','off','fontsize',7);
try, set(lg,'ItemTokenSize',[14 8]); catch, end
grid on; box on; xlim([min(Ymc) max(Ymc)]); ylim([-1 1]*max(abs(resid))*1e3*1.25);
set(gca,'fontname','Arial','fontsize',8,'gridalpha',0.15);
panelTag('(b)');

% ---------------- (c) the recovery distribution under six spacing priors ----------------
% Each prior is sampled in the physical variables and every sample evaluated by
% the surrogate (run_uq_priors3), so the curves are continuous distributions and
% not the step functions a weighted sum over the 315 grid values would give.
axes('Position',[0.695 0.20 0.150 0.72]); hold on;
Q = load('results/uq3_priors.mat'); PP = Q.P;
sty = { cBlue, '-'; cOrange, '--'; [0.30 0.60 0.30], '-.'; [0.55 0.35 0.65], ':'; ...
        [0.75 0.35 0.35], '-'; cGrey, '--' };
lab = {'Lognormal','Exponential','Gamma','Power law 2','Power law 3','Uniform'};
pr = linspace(0.001, 0.999, numel(PP(1).cdfx));
hh = [];
for i = 1:numel(PP)
  hh(i) = plot(PP(i).cdfx, pr, sty{i,2}, 'color', sty{i,1}, 'linewidth', 1.3); %#ok<AGROW>
end
xlabel({'Recovery,','fraction of oil in place'}); ylabel('Cumulative probability');
grid on; box on; ylim([0 1]); xlim([0 0.6]); set(gca,'xtick',0:0.2:0.6);
set(gca,'fontname','Arial','fontsize',8,'gridalpha',0.15);
% Drawn as the cumulative probability, so that P10 on the axis is the 10th
% percentile the table reports. No corner of this panel is free of curves, so
% the legend stands outside it, to the right.
lg = legend(hh, lab, 'box','off','fontsize',7);
try, set(lg,'ItemTokenSize',[12 8]); catch, end
lp = get(lg,'Position');
set(lg,'Position',[0.855 0.20+0.5*0.72-0.5*lp(4), lp(3), lp(4)]);
panelTag('(c)');

print(f,'-dpng','-r600','figures/figUQ3_field.png'); close(f);
fprintf('Figure: figUQ3_field.png (600 dpi, 7.2 by 2.4 in)\n');

% ---------------- the numbers the caption quotes ----------------
fprintf('panel a: selected tolerance %.0e, ranks (%d,%d), surrogate RMS %.3e\n', ...
        tol(iSel), A.TT(iSel).ranks(1), A.TT(iSel).ranks(2), A.TT(iSel).rms);
fprintf('panel b: %d held-out runs, RMS %.3e, p95 %.3e, max %.3e, sd of the quantity %.4f\n', ...
        numel(Ymc), A.TT(iSel).rms, A.TT(iSel).p95, A.TT(iSel).maxe, std(Ymc));
fprintf('panel c: mean over the six priors from %.4f to %.4f, spread %.4f (sampled)\n', ...
        min([PP.mean]), max([PP.mean]), max([PP.mean])-min([PP.mean]));
fprintf('single-rate against multirate over the prior: sd %.4f against %.4f\n', ...
        std(Ymc_sr), std(Ymc));
end

% ================================================================
function w = quadW(nodes, type, par)
nodes = nodes(:);
switch lower(type)
  case 'lognormal',   f = exp(-0.5*((log(nodes)-par(1))/par(2)).^2)./nodes;
  case 'normal',      f = exp(-0.5*((nodes-par(1))/par(2)).^2);
  case 'exponential', f = exp(-nodes/par(1));
  case 'gamma',       f = nodes.^(par(1)-1).*exp(-nodes/par(2));
  case 'powerlaw',    f = nodes.^(-par(1));
  case 'uniform',     f = ones(size(nodes));
end
h = zeros(size(nodes));
h(1) = (nodes(2)-nodes(1))/2; h(end) = (nodes(end)-nodes(end-1))/2;
for i = 2:numel(nodes)-1, h(i) = (nodes(i+1)-nodes(i-1))/2; end
w = f.*h; w = w/sum(w);
end

function [ys, cw] = weightedCdf(Y, w)
W = w{1};
for k = 2:numel(w)
  W = reshape(W(:)*w{k}(:).', [], 1);
end
[ys, idx] = sort(Y(:));
cw = cumsum(W(idx));
end
