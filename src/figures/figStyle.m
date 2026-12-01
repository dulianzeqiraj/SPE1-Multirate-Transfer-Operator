function S = figStyle()
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
%FIGSTYLE  Colours, sizes and helpers shared by the figures of the article.
%
%   One colour per closure, the same in every figure: multirate teal,
%   single rate purple, nested shells green, Kazemi orange, resolved
%   reference black. The first three are taken from the viridis map.

S.multi  = [0.129 0.569 0.549];
S.single = [0.283 0.141 0.458];
S.shell  = [0.369 0.788 0.384];
S.kazemi = [0.851 0.373 0.008];
S.ref    = [0 0 0];
S.grey   = [0.55 0.55 0.55];
S.font   = 'Arial';
S.fs     = 8;
S.lw     = 1.3;
S.width  = 6.5;                                   % printed width [in]
S.ax = @(a) set(a, 'fontname','Arial', 'fontsize',8, 'box','on', 'tickdir','out', ...
                'linewidth',0.6, 'xcolor',[0.15 0.15 0.15], 'ycolor',[0.15 0.15 0.15]);
S.map = @(n) viridisLike(n);
end

function c = viridisLike(n)
% n colours along the viridis map, from its nine anchor colours
a = [0.267 0.005 0.329; 0.283 0.141 0.458; 0.254 0.265 0.530; 0.207 0.372 0.553; 0.164 0.471 0.558
     0.128 0.567 0.551; 0.135 0.659 0.518; 0.267 0.749 0.441; 0.478 0.821 0.318; 0.741 0.873 0.150];
c = interp1(linspace(0,1,size(a,1)), a, linspace(0,1,max(n,2)));
c = c(1:n,:);
end
