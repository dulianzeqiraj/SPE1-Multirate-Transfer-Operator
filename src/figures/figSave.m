function figSave(f, name)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
%FIGSAVE  Write a figure to figures/<name>.png at 600 dpi and close it.
if ~exist('figures','dir'), mkdir('figures'); end
print(f, '-dpng', '-r600', fullfile('figures', [name '.png']));
p = get(f, 'position');
close(f);
fprintf('Figure: figures/%s.png (600 dpi, %.1f by %.1f in)\n', name, p(3), p(4));
end
