function figuresTT()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
% Figure 3 (SPE style): tensor-train compression and low-rank UQ.
% (a) singular-value decay of the two unfoldings with the TT ranks marked;
% (b) operator response slice at tau_ref over saturation and stress;
% (c) Monte Carlo distribution of the QoI with the TT mean and TT +/- std.
% Figure style: Arial, axis labels as "Quantity, unit", no
% in-plot titles, panel tags (a)/(b)/(c), 600 dpi output.
% Make the package self-locating: resolve the package root from this file's
% own location, add the code folders to the path, and ensure the output
% folders exist, so the script runs from any current directory.
pkgRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(pkgRoot); addpath(pkgRoot); addpath(genpath(fullfile(pkgRoot,'src')));
if ~exist('results','dir'), mkdir('results'); end
if ~exist('figures','dir'), mkdir('figures'); end
if exist('OCTAVE_VERSION','builtin'), graphics_toolkit('gnuplot'); end
S=load('results/res_tt.mat'); R=S.Rout;
cBlue=[46 84 150]/255; cOrange=[217 123 43]/255;
A=R.R; [n1,n2,n3]=size(A);

f=figure('visible','off','units','inches','position',[0 0 7.2 2.4],'color','w','PaperPositionMode','auto');
% -- (a) singular-value decay of the two unfoldings --
A1=reshape(A,n1,n2*n3); s1=svd(A1); s1=s1/s1(1);
M=reshape(A,n1*n2,n3); s2=svd(M); s2=s2/s2(1);
subplot(1,3,1);
semilogy(1:numel(s1), s1,'o-','color',cBlue,'linewidth',1.3,'markersize',4,'markerfacecolor',cBlue); hold on;
semilogy(1:numel(s2), s2,'s--','color',cOrange,'linewidth',1.3,'markersize',4,'markerfacecolor',cOrange);
semilogy(R.r1,s1(R.r1),'p','color',cBlue,'markersize',10,'markerfacecolor',cBlue);
semilogy(R.r2,s2(R.r2),'p','color',cOrange,'markersize',10,'markerfacecolor',cOrange);
xlabel('Singular-value index'); ylabel('Normalized singular value');
lg=legend({'Unfolding 1 (\tau)','Unfolding 2 (\tau,S)','TT rank r_1','TT rank r_2'},'location','northeast','box','off'); try, set(lg,'ItemTokenSize',[14 8]); catch, end
grid on; box on; xlim([1 15]); ylim([1e-10 2]);
set(gca,'fontname','Arial','fontsize',8,'gridalpha',0.15);
panelTag('(a)');
% -- (b) response slice R(tau_ref, S, sigma') --
subplot(1,3,2);
Rslice=squeeze(A(R.itau,:,:));
imagesc(R.sig, R.Sw, Rslice); set(gca,'ydir','normal');
colormap(parula_()); cb=colorbar; ylabel(cb,'Matrix uptake, fraction');
set(cb,'fontname','Arial','fontsize',8);
xlabel('Effective normal stress, MPa'); ylabel('Water saturation, fraction');
set(gca,'fontname','Arial','fontsize',8);
panelTag('(b)');
% -- (c) low-rank UQ vs Monte Carlo --
subplot(1,3,3); hold on;
[hc,he]=hist(R.qmc, 40); bar(he, hc/sum(hc)/(he(2)-he(1)), 'facecolor',[0.8 0.85 0.92],'edgecolor','none');
yl=ylim;
plot([R.meanTT R.meanTT], yl,'-','color',cBlue,'linewidth',1.6);
plot([R.meanTT-R.stdTT R.meanTT-R.stdTT], yl,'--','color',cOrange,'linewidth',1.3);
plot([R.meanTT+R.stdTT R.meanTT+R.stdTT], yl,'--','color',cOrange,'linewidth',1.3);
xlabel('Matrix uptake at \tau_{ref}, fraction'); ylabel('Probability density');
lg=legend({'Monte Carlo','TT mean','TT mean \pm std'},'location','northwest','box','off'); try, set(lg,'ItemTokenSize',[14 8]); catch, end
grid on; box on;
set(gca,'fontname','Arial','fontsize',8,'gridalpha',0.15);
panelTag('(c)');
print(f,'-dpng','-r600','figures/figTT_uq.png'); close(f);
fprintf('Figure: figTT_uq.png (600 dpi)\n');
end

function m=parula_()
m=[0.2081 0.1663 0.5292; 0.078 0.504 0.838; 0.187 0.685 0.719; ...
   0.208 0.718 0.472; 0.564 0.749 0.235; 0.994 0.75 0.237; 0.976 0.984 0.054];
x=linspace(0,1,size(m,1)); xi=linspace(0,1,64);
m=[interp1(x,m(:,1),xi).' interp1(x,m(:,2),xi).' interp1(x,m(:,3),xi).'];
end
