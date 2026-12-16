%% FIG_S1_CLIMATOLOGY  Fig. S1 of Online Resource 1 (no refitting needed)
%  Monthly mean temperature, rainfall and the habitat fraction implied by
%  monthly mean rainfall at the fitted half-saturation rainfall r_1/2 of
%  model H0, for the six patches, 2003-2022. Central and NE-Laos border are
%  drawn thicker. Writes FigS1.eps, FigS1.pdf and FigS1.png and
%  climatology_S1.csv (the plotted values).
%
%  Check values: fitted r_1/2 = 0.145 mm/day; the habitat fraction ranges
%  from about 0.58 (NE interior, December) to 0.99.

clear; clc; close all;
[S, C, ~, edges] = load_patch_data('.', 5);
n = S.n;
B = readtable('best_params.csv');
th = B.H0; th = th(~isnan(th));
Rhalf = exp(th(2*n + 3));                    % log_Rhalf of the H0 fit
k0 = 0.1;

[Tm, Rm, Gm] = climatology_S1(C, edges, Rhalf, k0);
fprintf('r_1/2 = %.3f mm/day; habitat fraction range %.2f-%.2f\n', Rhalf, min(Gm(:)), max(Gm(:)));

% save the plotted values
rows = {}; vals = [];
lab = {'T', 'rain', 'habitat'}; X = {Tm, Rm, Gm};
for v = 1:3
    for i = 1:n, rows{end+1, 1} = sprintf('%s_%s', lab{v}, S.names{i}); vals(end+1, :) = X{v}(i, :); end %#ok<SAGROW>
end
writetable(array2table(vals, 'RowNames', rows, 'VariableNames', ...
    {'Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec'}), ...
    'climatology_S1.csv', 'WriteRowNames', true);

% figure: colour plus marker and line style for each patch (prints in grey too)
cols = [37 125 224; 244 114 48; 0 184 148; 242 166 0; 238 127 172; 0 138 23]/255;
mk   = {'o', 's', '^', 'd', 'v', 'p'};
ls   = {'-', '--', '-.', '-', ':', '--'};
ylab = {'Mean temperature (\circC)', 'Rainfall (mm/day)', 'Habitat, fraction of maximum'};
fig = figure('Units', 'centimeters', 'Position', [2 2 18.3 7.2], 'Color', 'w');
for v = 1:3
    ax = subplot(1, 3, v); hold(ax, 'on');
    for i = 1:n
        lw = 1.0 + 1.0*any(i == [2 4]);
        plot(ax, 1:12, X{v}(i, :), 'LineStyle', ls{i}, 'Marker', mk{i}, 'MarkerSize', 4, ...
             'MarkerFaceColor', cols(i, :), 'Color', cols(i, :), 'LineWidth', lw);
    end
    set(ax, 'XTick', 1:2:11, 'XTickLabel', {'Jan','Mar','May','Jul','Sep','Nov'}, ...
        'FontName', 'Arial', 'FontSize', 8, 'Box', 'off', 'YGrid', 'on', 'TickDir', 'out');
    xlim(ax, [0.5 12.5]); ylabel(ax, ylab{v});
    if v == 3, ylim(ax, [0 1.02]); end
end
lg = legend(ax, S.names, 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 7);
lg.Position = [0.05 0.005 0.9 0.05];
for a = findall(fig, 'Type', 'axes').'
    p = a.Position; a.Position = [p(1) 0.22 p(3) 0.72];
end
exportgraphics(fig, 'FigS1.eps', 'ContentType', 'vector');
exportgraphics(fig, 'FigS1.pdf', 'ContentType', 'vector');
exportgraphics(fig, 'FigS1.png', 'Resolution', 600);
