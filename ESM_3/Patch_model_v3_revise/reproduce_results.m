%% REPRODUCE_RESULTS  Seasonal-profile fits of the v2 patch model
%  Reproduces, in MATLAB, the fits run during model development:
%    H0  climate only (local transmission, no movement, no importation)
%    H2  + importation: Laos -> NE-Laos border, Cambodia -> East-Cambodia border
%        (real OpenDengue series)
%  and the placebo test (Cambodia -> South, a patch with no Cambodian border).
%  Starts from the best parameters found (best_params.csv). Set doRefit =
%  true to re-optimise from there (fminsearch; ~10-30 min per model).
%
%  Expected (Python fits): negLL  H0 -22.23 | H2 -26.20 | placebo -27.75

clear; clc; close all;
doRefit   = false;
doR0      = true;     % patch R0 and periodic R0 of the H0 fit (a few minutes)

[S, C, Y, edges] = load_patch_data('.', 5);
n = S.n;
par = default_params(S);
par.win = 14; par.k0 = 0.1; par.dt = 0.25;

% observed average seasonal profile and its standard errors
nyr  = size(Y, 2) / 12;
obs  = squeeze(mean(reshape(Y, n, 12, nyr), 3));       % n x 12 reported cases
lobs = log(obs);
se_log = readmatrix('se_log.csv');                      % n x 12, bootstrap SE of log mean

% importation drivers
JL = neighbour_J('laos_monthly_2002_2022.csv', C);
JC = neighbour_J('cambodia_monthly_2003_2022.csv', C);
Z0 = zeros(n, size(C.T, 2));
spec.H0.etaPatches = [];    spec.H0.Jmat = Z0;
spec.H2.etaPatches = [4 5]; spec.H2.Jmat = Z0; spec.H2.Jmat(4,:) = JL; spec.H2.Jmat(5,:) = JC;
spec.PL.etaPatches = 6;     spec.PL.Jmat = Z0; spec.PL.Jmat(6,:) = JC;

B = readtable('best_params.csv');                       % columns: name, H0, H2, PL
models = {'H0','H2','PL'};
labels = {'H0 climate only', 'H2 + importation (Laos, Cambodia)', 'Placebo: Cambodia -> South'};
phaseOf = @(Zm) mod(angle(sum(Zm .* exp(1i*2*pi*mod(0:size(Zm,2)-1, 12)/12), 2)), 2*pi)/(2*pi)*12 + 1;
obsPhase = phaseOf(Y ./ S.P);

fprintf('%-36s %8s %4s %8s   peak month by patch\n', 'Model', 'negLL', 'k', 'AIC');
fprintf('%-36s %8s %4s %8s   %s\n', 'Observed', '', '', '', mat2str(obsPhase.', 3));
for q = 1:numel(models)
    mdl = models{q};
    th = B.(mdl); th = th(~isnan(th));
    if doRefit
        lb = [log(0.05)*ones(n,1); log(0.003)*ones(n,1); log(1e-3); log(1/3650); log(0.1); log(1e-3)*ones(numel(spec.(mdl).etaPatches),1)];
        ub = [log(50)*ones(n,1);   log(0.2)*ones(n,1);   log(2);    log(2/365);  log(20);  log(1e4)*ones(numel(spec.(mdl).etaPatches),1)];
        f = @(x) profile_nll(min(max(x, lb), ub), spec.(mdl), S, C, edges, lobs, se_log, par);
        th = fminsearch(f, th, optimset('Display', 'iter', 'MaxFunEvals', 4000, 'MaxIter', 4000));
        th = min(max(th, lb), ub);
    end
    [nll, prof, Zm, pq] = profile_nll(th, spec.(mdl), S, C, edges, lobs, se_log, par);
    R.(mdl) = struct('th', th, 'nll', nll, 'prof', prof, 'par', pq, 'k', numel(th), ...
                     'AIC', 2*numel(th) + 2*nll, 'phase', phaseOf(Zm));
    fprintf('%-36s %8.2f %4d %8.2f   %s\n', labels{q}, nll, numel(th), R.(mdl).AIC, mat2str(R.(mdl).phase.', 3));
end
fprintf('\nH0 fit: waning %.1f years, Rhalf %.2f mm/day, reporting ratio %s\n', ...
        1/R.H0.par.omega/365, R.H0.par.Rhalf, mat2str(R.H0.par.rho.', 3));
fprintf('H2 importation strength eta (Laos->NE border, Cambodia->East): %s\n', ...
        mat2str(R.H2.par.eta([4 5]).', 4));
save('reproduced_fits.mat', 'R', 'S');

%% Figure: observed vs fitted seasonal profiles (per 100,000)
figure('Position', [100 100 1100 620]);
for i = 1:n
    subplot(2, 3, i); hold on; box off;
    sc = 1e5 / S.P(i);
    lo = obs(i,:).*exp(-1.96*se_log(i,:)); hi = obs(i,:).*exp(1.96*se_log(i,:));
    errorbar(1:12, obs(i,:)*sc, (obs(i,:)-lo)*sc, (hi-obs(i,:))*sc, 'ko', ...
             'MarkerFaceColor', [0.2 0.2 0.2], 'MarkerSize', 4, 'CapSize', 0);
    plot(1:12, R.H0.prof(i,:)*sc, '-',  'Color', [0.145 0.490 0.878], 'LineWidth', 2);
    plot(1:12, R.H2.prof(i,:)*sc, '--', 'Color', [0.957 0.447 0.188], 'LineWidth', 2);
    title(S.names{i}, 'FontWeight', 'normal'); xlim([0.5 12.5]);
    set(gca, 'XTick', 1:12, 'XTickLabel', num2cell('JFMAMJJASOND'));
    if mod(i, 3) == 1, ylabel('Reported cases /100k /month'); end
end
legend({'Observed (95% CI)', sprintf('H0 climate only (AIC %.1f)', R.H0.AIC), ...
        sprintf('H2 + importation (AIC %.1f)', R.H2.AIC)}, 'Location', 'southoutside', 'Orientation', 'horizontal');
exportgraphics(gcf, 'fig_seasonal_profiles_matlab.png', 'Resolution', 200);

%% Reproduction numbers of the H0 fit
if doR0
    p0 = R.H0.par; p0.Dh = 0; p0.u2 = zeros(n,1);
    E  = entomology(C, S.P, p0);
    yr = C.burninDays + (1:365*nyr);
    ento = struct('phi', mean(E.phi(:,yr),2), 'a2', mean(E.a2(:,yr),2), 'da', mean(E.da(:,yr),2), ...
                  'dm', mean(E.dm(:,yr),2), 'K', mean(E.K(:,yr),2), 'a', mean(E.a(:,yr),2), 'pdr', mean(E.pdr(:,yr),2));
    [R0a, Ri] = R0_autonomous(S, p0, ento);
    fprintf('\nIsolated-patch R0 (mean climate): %s; system R0 %.2f\n', mat2str(Ri.', 3), R0a);
    R0p = R0_periodic(S, p0, C.climYear);
    fprintf('Periodic R0 (climatological year, Wang-Zhao): %.2f\n', R0p);
end
