function figureWorkflow()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% Figure 1 of the article: the workflow, from the resolved single-block
% imbibition to the recovery distribution. Each stage names the scripts of
% this package that produce it and the section that reports it, so the figure
% doubles as a map of the released code.
%
% The stages drawn in orange are coupled to the mechanics by the fixed-stress
% split, which alternates flow and mechanics within each time step. All other
% sector runs are made at a prescribed effective stress, which is an input to
% them.
%
% Drawn at the printed width, 6.5 by 6.0 inches, Arial 8 for the stage
% titles and Arial 7 for the detail, 600 dpi, as the other figures.

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('figures','dir'), mkdir('figures'); end

cBlue  = [46 84 150]/255;
cOrng  = [217 123 43]/255;
cFill  = [239 243 250]/255;
cFill2 = [252 244 235]/255;
cGrey  = [0.35 0.35 0.35];

W = 6.5; H = 6.0;
f = figure('visible','off','units','inches','position',[0 0 W H], ...
           'color','w','PaperPositionMode','auto');
ax = axes('Position',[0 0 1 1]); hold(ax,'on');
set(ax,'xlim',[0 1],'ylim',[0 1],'visible','off');

% ------------------------------------------------------------- the stages
ttl = {'Resolved imbibition of one block, to capillary equilibrium'
       'Three closures calibrated on that curve'
       'Validation on resolved cases not used in the calibration'
       'Conservative implicit transfer in two solvers'
       'Numerical verification'
       'Sectors at a prescribed effective stress'
       'Sector coupled to the mechanics by the fixed-stress split'
       'Recovery distribution'};

det = {{'one-dimensional two-phase run, uptake normalized by equilibrium,', ...
        'time in units of the capillary time t_c of the block'}
       {'multirate spectrum by nonnegative least squares, 15 of 19 rates;', ...
        'single rate and nested shells, one parameter each'}
       {'16 rocks and fluids, stress law of the rates, square block, rising', ...
        'water level, floods along a resolved fracture; two forcings scored'}
       {'memory states eliminated within the step: sequential solver and', ...
        'fully implicit dual-porosity model of MRST, no added unknowns'}
       {'water balance, grid and time-step convergence of both solvers,', ...
        'compressibility limit, pressure-exchange term, cost'}
       {'slab and three-dimensional sectors, homogeneous and heterogeneous;', ...
        'four closures, the kernel in its target and supply forms'}
       {'linear elasticity by virtual elements, Barton-Bandis closure, checked', ...
        'against a monolithic solve; each stress effect switched on alone'}
       {'response surface in two dimensionless groups, 300 direct runs to', ...
        'check it, seven uncertain inputs, six spacing distributions'}};

scr = {{'run\_imb\_truth.m'}
       {'fit\_operators.m', 'fit\_minc\_shells.m'}
       {'run\_validation\_suite.m', 'score\_forcing.m', 'score\_kazemi.m'}
       {'mincFieldEval.m', 'MultirateMemory', 'TransferFunction.m'}
       {'run\_mass\_balance.m', 'run\_seq\_convergence.m', 'run\_fi\_slab.m'}
       {'run\_slab\_cases.m', 'run\_sector3d.m', 'run\_supply\_cases.m'}
       {'run\_sector\_coupled.m', 'sectorFI.m'}
       {'run\_uq\_surface.m', 'run\_uq\_analysis.m'}};

sec = {'Section 2.2'
       'Section 2.2'
       'Sections 3, 4.1'
       'Sections 2.3, 2.4'
       'Section 5'
       'Sections 6.1 to 6.3'
       'Sections 4.2, 6.4'
       'Section 7'};

grp = [1 1 1 1 1 1 2 1];        % orange: coupled to the mechanics

n = numel(ttl);
bx0 = 0.015; bx1 = 0.620;
ax0 = 0.650;
pad = 0.012; gap = 0.0185;
bh = (1 - 2*pad - (n-1)*gap)/n;

for i = 1:n
    yTop = 1 - pad - (i-1)*(bh+gap);
    yBot = yTop - bh;
    fillc = cFill; edgec = cBlue;
    if grp(i) == 2, fillc = cFill2; edgec = cOrng; end
    rectangle('Position',[bx0 yBot bx1-bx0 bh], 'Curvature',[0.04 0.14], ...
              'FaceColor',fillc,'EdgeColor',edgec,'LineWidth',0.9);
    text(bx0+0.016, yTop-0.26*bh, ttl{i}, 'fontname','Arial','fontsize',8, ...
         'fontweight','bold','color',[0.12 0.12 0.12],'interpreter','tex');
    d = det{i};
    yStart = [0.58 0.50 0.46];            % keeps the first line clear of the title
    y1 = yStart(numel(d));
    for k = 1:numel(d)
        text(bx0+0.016, yTop-(y1+0.20*(k-1))*bh, d{k}, 'fontname','Arial', ...
             'fontsize',7,'color',cGrey,'interpreter','tex');
    end
    s = [scr{i}, sec(i)];
    y2 = 0.52 - (numel(s)-1)*0.105;       % the code block, vertically centred
    for k = 1:numel(s)
        if k <= numel(scr{i})
            text(ax0, yTop-(y2+0.21*(k-1))*bh, s{k}, 'fontname','Courier New', ...
                 'fontsize',6.5,'color',edgec,'interpreter','tex');
        else
            text(ax0, yTop-(y2+0.21*(k-1))*bh, s{k}, 'fontname','Arial', ...
                 'fontsize',7,'fontangle','italic','color',cGrey,'interpreter','tex');
        end
    end
    if i < n
        xm = (bx0+bx1)/2;
        plot([xm xm],[yBot yBot-gap*0.45],'-','color',[0.5 0.5 0.5],'linewidth',0.9);
        hw = 0.009; hh = gap*0.45;
        patch([xm-hw xm+hw xm],[yBot-gap+hh yBot-gap+hh yBot-gap], ...
              [0.5 0.5 0.5],'edgecolor','none');
    end
end

print(f,'-dpng','-r600','figures/figWorkflow.png'); close(f);
fprintf('Figure: figures/figWorkflow.png (600 dpi, %.1f by %.1f in)\n', W, H);
end
