%% RUN_SCENARIOS  Decision analysis on the fitted climate-only model (H0)
%  Same vector-control budget allocated in space (uniform, burden-weighted,
%  border-only) and in time (year-round, fixed calendar windows, or
%  triggered by observed surveillance data from the border, the nation or
%  Central). Repeated for three levels of human movement between patches,
%  because the fit cannot identify movement (D_h -> 0) and spatial
%  allocation results depend on it.
%  Trigger thresholds and burden weights use 2003-2012 data only, so the
%  2013-2022 evaluation is out of sample.
%  Expected (D_h = 0): uniform 11.6%, burden-weighted 13.0%, border-only
%  15.7%, triggered by border 9.6%, by national 8.2%, by Central 8.1%.
%  Saves Fig. 4 of the paper as Fig4.pdf / Fig4.eps / Fig4.png and the
%  numbers as control_scenarios.csv.

clear; clc;
[S, C, Y, edges] = load_patch_data('.', 5);
par = default_params(S); par.win = 14; par.k0 = 0.1; par.dt = 0.25;
B = readtable('best_params.csv'); th = B.H0(~isnan(B.H0));
ubar = 0.05;   % person-days of control per person per year
W    = 120;    % length of seasonal campaigns (days)
DhSet = [0 1e-3 1e-2];
for k = 1:numel(DhSet)
    Res{k} = scenario_core(S, C, Y, edges, par, th, DhSet(k), ubar, W); %#ok<SAGROW>
end
V = [Res{1}.AvertedPct Res{2}.AvertedPct Res{3}.AvertedPct];
Tab = table(Res{1}.Scenario, V(:,1), V(:,2), V(:,3), ...
    'VariableNames', {'Scenario', 'Dh_0', 'Dh_0p001', 'Dh_0p01'});
disp(Tab); writetable(Tab, 'control_scenarios.csv');

% ---------------- Fig. 4 of the main text ----------------
% rows of scenario_core output shown in the paper, top to bottom
idx = [1 2 3 7 8 13 12 14 15 16];
lab = {'Where: year-round, uniform', 'Where: year-round, burden-weighted', ...
       'Where: year-round, border patches only', 'When: fixed calendar, from 1 May', ...
       'When: fixed calendar, from 1 June', 'When: triggered by NE-Laos border data', ...
       'When: triggered by national data', 'When: triggered by Central data', ...
       'Both: from 1 May, burden-weighted', 'Both: from 1 May, border only'};
cols = [0.518 0.725 0.953; 0.145 0.490 0.878; 0.059 0.290 0.588];
y = numel(idx):-1:1; h = 0.26;
figure('Units', 'centimeters', 'Position', [2 2 12 13.2]); hold on;
hb = gobjects(1, 3);
for j = 1:3
    hb(j) = barh(y + (2-j)*h, V(idx, j), h - 0.03, 'FaceColor', cols(j,:), ...
                 'EdgeColor', [0.13 0.13 0.13], 'LineWidth', 0.3);
end
plot([0 0], [0.4 numel(idx)+0.6], '-', 'Color', [0.33 0.33 0.33], 'LineWidth', 0.8);
set(gca, 'YTick', fliplr(y), 'YTickLabel', fliplr(lab), 'XGrid', 'on', 'FontSize', 7.5, 'TickLength', [0 0]);
ylim([0.4 numel(idx)+0.6]); box off;
xlabel('Reported cases averted, 2013-2022 (%)');
lg = legend(hb, {'None (fitted, D_h = 0)', 'Weak (D_h = 0.001/day)', 'Moderate (D_h = 0.01/day)'}, ...
            'Location', 'southoutside', 'Box', 'off', 'FontSize', 7);
title(lg, 'Human movement between patches');
save_fig(gcf, 'Fig4', {'pdf', 'eps', 'png'});           % Fig4.pdf / .eps / .png
