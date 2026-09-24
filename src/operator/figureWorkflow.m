function figureWorkflow()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% Figure 1 of the article: the workflow, from the resolved single-block
% imbibition to the field-scale reserves distribution. Each stage names the
% scripts of this package that produce it and the section that reports it,
% so the figure doubles as a map of the released code.
%
% The only iterated stage is the fixed-stress split, which alternates flow
% and mechanics within each time step. The field runs are made at a fixed
% effective stress, which is an input to them, so no other loop is drawn.
%
% Drawn at the printed width, 6.5 by 5.4 inches, Arial 8 for the stage
% titles and Arial 7 for the detail, 600 dpi, as the other figures.

pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('figures','dir'), mkdir('figures'); end

cBlue  = [46 84 150]/255;
cOrng  = [217 123 43]/255;
cFill  = [239 243 250]/255;
cFill2 = [252 244 235]/255;
cGrey  = [0.35 0.35 0.35];

W = 6.5; H = 5.4;
f = figure('visible','off','units','inches','position',[0 0 W H], ...
           'color','w','PaperPositionMode','auto');
ax = axes('Position',[0 0 1 1]); hold(ax,'on');
set(ax,'xlim',[0 1],'ylim',[0 1],'visible','off');

% ------------------------------------------------------------- the stages
ttl = {'Resolved single-block imbibition'
       'Transfer closures fitted to that curve'
       'Stress dependence of the operator'
       'Fixed-stress poroelastic coupling'
       'Field-scale black-oil deployment'
       'Validation against resolved references'
       'Reserves distribution and its prior'};

det = {{'fine-grid two-phase capillary drive of one matrix block, R(t)'}
       {'multirate spectrum by nonnegative least squares, 7 of 30 rates;', ...
        'nested shells with one parameter; single-rate Kazemi with two'}
       {'Barton-Bandis closure sets the aperture, the cubic law sets the', ...
        'fracture permeability, matrix compaction modulates the spectrum'}
       {'MPSA and MPFA discretization, stabilization \alpha^2/K_{dr} added to both', ...
        'sides, flow and mechanics alternated within each time step'}
       {'matrix as multiple interacting continua in MRST at a fixed effective', ...
        'stress, wells and production curves, cross-checked fully implicitly'}
       {'discrete-fracture reference scored out of sample by a rolling-', ...
        'origin split, plus the dual-porosity and nested-shell baselines'}
       {'315-run campaign over the three inputs (L, S*, \sigma\prime), tensor-train', ...
        'surrogate, reserves distribution under six spacing priors'}};

scr = {{'run\_imb\_truth.m'}
       {'fit\_operators.m', 'fit\_minc\_shells.m'}
       {'run\_stress\_transfer.m', 'run\_stress\_axes.m'}
       {'run\_fixedstress\_poro.m'}
       {'run\_minc\_field.m', 'mincFieldEval.m', 'run\_field3d.m'}
       {'run\_dfm\_oos.m', 'run\_minc\_baselines.m'}
       {'run\_field\_uq3.m', 'ttsvd\_nd.m', 'run\_uq\_priors3.m'}};

sec = {'Section 5.4'
       'Sections 2.1, 5.6'
       'Sections 3.2, 3.3'
       'Section 3.4'
       'Sections 5.1 to 5.3'
       'Sections 5.4 to 5.6'
       'Section 4'};

grp = ones(1,7);                % one colour: the flow is linear, nothing to group

n = numel(ttl);
bx0 = 0.015; bx1 = 0.620;
ax0 = 0.650;
pad = 0.012; gap = 0.0205;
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
