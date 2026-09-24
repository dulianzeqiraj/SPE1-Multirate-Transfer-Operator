function panelTag(s)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
%PANELTAG  Panel label placed just outside the top-left corner of the axes.
%
%   Inside the axes a label has to be put where the data happen not to be, which
%   stops being true as soon as the data change. Placed above the box it cannot
%   overlap a curve, a marker or a legend whatever they do, and it reads the same
%   in every panel of every figure.
%
%   The axes are left exactly where they are. Shrinking them to make room made
%   MATLAB re-lay out the outer box and pushed the x-axis labels onto the bottom
%   edge of the canvas, which is worse than the problem being solved; the default
%   top margin is enough for a 9 point label.

text(0, 1.02, s, 'units','normalized', 'fontname','Arial', 'fontsize',9, ...
     'fontweight','bold', 'HorizontalAlignment','left', ...
     'VerticalAlignment','bottom', 'clipping','off');
end
