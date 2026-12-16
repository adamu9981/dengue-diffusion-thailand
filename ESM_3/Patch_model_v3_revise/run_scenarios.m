%% RUN_SCENARIOS  Decision analysis on the fitted climate-only model (H0)
%  Same vector-control budget allocated in space (uniform, burden-weighted,
%  border-only) and in time (year-round, fixed calendar windows, or
%  triggered by observed surveillance data from the border, the nation or
%  Central). Repeated for three levels of human movement between patches,
%  because the fit cannot identify movement (D_h -> 0) and spatial
%  allocation results depend on it.
%  Expected (checked in Octave, D_h = 0): uniform 11.6%, burden-weighted
%  13.5%, border-only 15.7%, triggered by border 13.0%, by Central 12.1%.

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
Tab = table(Res{1}.Scenario, Res{1}.AvertedPct, Res{2}.AvertedPct, Res{3}.AvertedPct, ...
    'VariableNames', {'Scenario', 'Dh_0', 'Dh_0p001', 'Dh_0p01'});
disp(Tab); writetable(Tab, 'control_scenarios.csv');

figure('Position', [100 100 900 650]);
barh(flipud([Tab.Dh_0 Tab.Dh_0p001 Tab.Dh_0p01]), 'grouped');
set(gca, 'YTick', 1:height(Tab), 'YTickLabel', flipud(Tab.Scenario)); box off;
xlabel('Reported cases averted nationally, 2013-2022 (%)');
legend({'D_h = 0 (fitted)', 'D_h = 0.001/day', 'D_h = 0.01/day'}, 'Location', 'southoutside', 'Orientation', 'horizontal');
colororder([0.518 0.725 0.953; 0.145 0.490 0.878; 0.059 0.290 0.588]);
exportgraphics(gcf, 'fig_control_scenarios_matlab.png', 'Resolution', 200);
