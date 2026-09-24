function figuresFS()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% Figure 2 (SPE style): dynamic fixed-stress split with stress-dependent transfer.
% (a) geometric contraction of the split iteration (representative step);
% (b) fracture-pressure decline, stress-aware vs stress-blind;
% (c) cumulative production, stress-aware vs stress-blind (the stress-blind
%     overestimate is computed and printed by run_fixedstress).
% Data: results/res_fixedstress.mat (run_fixedstress). Figure style:
% Arial, "Quantity, unit" axis labels, no in-plot titles, panel tags,
% grayscale-safe line styles, 600 dpi.
% Make the package self-locating: resolve the package root from this file's
% own location, add the code folders to the path, and ensure the output
% folders exist, so the script runs from any current directory.
pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
if ~exist('figures','dir'), mkdir('figures'); end
if exist('OCTAVE_VERSION','builtin'), graphics_toolkit('gnuplot'); end
S=load('results/res_fixedstress.mat'); R=S.R;
Q=load('results/res_fs_poro_p030.mat');     % the poroelastic split, run_fixedstress_poro
cBlue=[46 84 150]/255; cOrange=[217 123 43]/255; cGrey=[0.45 0.45 0.45];

f=figure('visible','off','units','inches','position',[0 0 7.2 2.4],'color','w','PaperPositionMode','auto');
% -- (a) split convergence on the DISCRETIZED POROELASTIC PROBLEM --
% The panel the submitted version carried came from a lumped two-cell model with
% no grid and no mechanics, so it could say nothing about mesh independence. This
% one shows the residual of the split on the multipoint stress and flux
% discretization at three refinements, and the drained split for contrast.
subplot(1,3,1); hold on;
sty={'-','--',':'}; hh=[]; lbl={};
for i=1:numel(Q.RH)
  r=Q.RH(i).res(:);
  isFS=~isempty(strfind(Q.RH(i).label,'Fixed stress'));
  if isFS
    k=numel(hh)+1;
    hh(end+1)=semilogy(1:numel(r), r, sty{min(k,3)}, 'color',cBlue,'linewidth',1.3); %#ok<AGROW>
  elseif ~isempty(strfind(Q.RH(i).label,'soft'))
    hh(end+1)=semilogy(1:numel(r), r, '-', 'color',cOrange,'linewidth',1.5); %#ok<AGROW>
  else
    hh(end+1)=semilogy(1:numel(r), r, '--','color',cGrey,'linewidth',1.2); %#ok<AGROW>
  end
  lbl{end+1}=Q.RH(i).label; %#ok<AGROW>
end
set(gca,'yscale','log');
xlabel('Split iteration, count'); ylabel('Relative residual, dimensionless');
grid on; box on; ylim([1e-15 1e7]);
set(gca,'fontname','Arial','fontsize',8,'gridalpha',0.15);
% The three fixed-stress curves coincide, which is the point of showing them, so
% one entry stands for all three and the caption names the grids. The legend is
% placed in the band between the diverging drained curve and the converging
% ones, which is empty from the twelfth iteration on.
iFS = find(~cellfun(@isempty, strfind(lbl, 'Fixed stress')), 1);
iDR = find(~cellfun(@isempty, strfind(lbl, 'reference')), 1);
iSO = find(~cellfun(@isempty, strfind(lbl, 'soft')), 1);
lg=legend(hh([iFS iDR iSO]), {'Fixed stress','Drained, reference','Drained, soft rock'}, ...
          'box','off','fontsize',7);
try, set(lg,'ItemTokenSize',[12 8]); catch, end
axp = get(gca,'Position'); lp = get(lg,'Position');
set(lg,'Position',[axp(1)+0.40*axp(3), axp(2)+0.47*axp(4), lp(3), lp(4)]);
panelTag('(a)');
% -- (b) fracture pressure decline --
subplot(1,3,2); hold on;
plot(R.A.t, R.A.PF,'-','color',cBlue,'linewidth',1.5);
plot(R.B.t, R.B.PF,'--','color',cOrange,'linewidth',1.5);
xlabel('Time, days'); ylabel('Fracture pressure, bar');
lg=legend({'Stress-aware','Stress-blind'},'location','northeast','box','off'); try, set(lg,'ItemTokenSize',[14 8]); catch, end
grid on; box on;
set(gca,'fontname','Arial','fontsize',8,'gridalpha',0.15);
panelTag('(b)');
% -- (c) cumulative production, normalized by the stress-aware total --
subplot(1,3,3); hold on;
plot(R.A.t, R.A.QC/R.A.QC(end),'-','color',cBlue,'linewidth',1.5);
plot(R.B.t, R.B.QC/R.A.QC(end),'--','color',cOrange,'linewidth',1.5);
xlabel('Time, days'); ylabel({'Cumulative production,','fraction of stress-aware total'});
lg=legend({'Stress-aware','Stress-blind'},'location','southeast','box','off'); try, set(lg,'ItemTokenSize',[14 8]); catch, end
grid on; box on;
ylim([0 1.1*max(R.B.QC/R.A.QC(end))]);   % headroom, so the stress-blind curve is not read as cut
set(gca,'fontname','Arial','fontsize',8,'gridalpha',0.15);
panelTag('(c)');
print(f,'-dpng','-r600','figures/figFS_fixedstress.png'); close(f);
fprintf('Figure: figFS_fixedstress.png (600 dpi)\n');
end
