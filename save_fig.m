function save_fig(fig, name, formats)
%SAVE_FIG  Save a figure as vector PDF (and optionally PNG / EPS).
%   save_fig(fig, 'Fig2')                 -> Fig2.pdf and Fig2.png
%   save_fig(fig, 'Fig2', {'pdf','eps'})  -> chosen formats only
%   PDF and EPS are vector graphics, cropped to the figure content.
%   Uses exportgraphics (MATLAB R2020a or later); on older versions it
%   falls back to print with the paper size set to the figure size.

if nargin < 3, formats = {'pdf', 'png'}; end
if ischar(formats), formats = {formats}; end
useExport = exist('exportgraphics', 'file') == 2 || exist('exportgraphics', 'builtin') == 5;

for k = 1:numel(formats)
    f = lower(formats{k});
    file = [name '.' f];
    if useExport
        switch f
            case {'pdf', 'eps'}
                exportgraphics(fig, file, 'ContentType', 'vector', 'BackgroundColor', 'white');
            otherwise
                exportgraphics(fig, file, 'Resolution', 600);
        end
    else
        set(fig, 'PaperPositionMode', 'auto', 'PaperUnits', 'points');
        pos = get(fig, 'PaperPosition');
        set(fig, 'PaperSize', pos(3:4), 'PaperPosition', [0 0 pos(3:4)]);
        switch f
            case 'pdf', print(fig, file, '-dpdf', '-painters');
            case 'eps', print(fig, file, '-depsc', '-painters');
            otherwise,  print(fig, file, '-dpng', '-r600');
        end
    end
    fprintf('saved %s\n', file);
end
end
