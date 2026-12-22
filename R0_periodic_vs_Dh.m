%% R0_PERIODIC_VS_DH  Periodic basic reproduction number against human diffusion
%  Wang-Zhao R0 of the climatological year for the fitted model H0 at
%  several values of the diffusion coefficient D_h (kappa = 0.5), as shown
%  by the squares in Fig. 2 of the main text, together with the autonomous
%  (mean-climate) R0 of Theorem 3.4.
%
%  Expected periodic R0 (Python run used in the paper):
%    D_h = 0: 6.65 | 1e-3: 6.65 | 1e-2: 6.60 | 0.1: 6.31 | 1: 5.91 | 10: 5.70
%  Saves Fig. 2 of the paper as Fig2.pdf / Fig2.eps / Fig2.png, with the
%  bounds max_i R_i and min_i R_i and the population-weighted limit.
%  Run time: a few minutes per value (ode45 monodromy inside a bisection).

clear; clc;
[S, C, Y, edges] = load_patch_data('.', 5);
n = S.n;
par = default_params(S);
par.win = 14; par.k0 = 0.1; par.dt = 0.25;

B  = readtable('best_params.csv');
th = B.H0; th = th(~isnan(th));
nyr = size(Y, 2) / 12;
lobs = log(squeeze(mean(reshape(Y, n, 12, nyr), 3)));
se_log = readmatrix('se_log.csv');
spec.etaPatches = []; spec.Jmat = zeros(n, size(C.T, 2));
[~, ~, ~, p0] = profile_nll(th, spec, S, C, edges, lobs, se_log, par);
p0.u2 = zeros(n, 1); p0.kappa = 0.5;

% mean-climate rates for the autonomous R0
E  = entomology(C, S.P, p0);
yr = C.burninDays + (1:365*nyr);
ento = struct('phi', mean(E.phi(:,yr),2), 'a2', mean(E.a2(:,yr),2), 'da', mean(E.da(:,yr),2), ...
              'dm', mean(E.dm(:,yr),2), 'K', mean(E.K(:,yr),2), 'a', mean(E.a(:,yr),2), 'pdr', mean(E.pdr(:,yr),2));

Dh = [0 1e-4 1e-3 1e-2 3e-2 1e-1 1 10];
R0a = zeros(size(Dh)); R0p = zeros(size(Dh));
fprintf('%10s %12s %12s\n', 'D_h', 'autonomous', 'periodic');
for q = 1:numel(Dh)
    p = p0; p.Dh = Dh(q);
    R0a(q) = R0_autonomous(S, p, ento);
    R0p(q) = R0_periodic(S, p, C.climYear);
    fprintf('%10.0e %12.3f %12.3f\n', Dh(q), R0a(q), R0p(q));
end
writetable(table(Dh(:), R0a(:), R0p(:), 'VariableNames', {'Dh', 'R0_autonomous', 'R0_periodic'}), ...
           'R0_vs_Dh.csv');

% ---------------- Fig. 2 of the main text ----------------
p0.Dh = 0;
[~, Ri] = R0_autonomous(S, p0, ento);                   % isolated-patch R_i
Rlim = sqrt(sum(S.P(:).*Ri(:).^2) / sum(S.P(:)));       % limit D_h -> infinity
Dfine = logspace(-5, 2, 80);                            % fine grid for the solid curve
R0f = zeros(size(Dfine));
for q = 1:numel(Dfine)
    p = p0; p.Dh = Dfine(q);
    R0f(q) = R0_autonomous(S, p, ento);
end
[Rmax, imax] = max(Ri); [Rmin, imin] = min(Ri);
fprintf('max R_i %.2f (%s), min R_i %.2f (%s), limit %.3f\n', Rmax, S.names{imax}, Rmin, S.names{imin}, Rlim);

blue = [0.145 0.490 0.878]; orange = [0.957 0.447 0.188]; grey = [0.33 0.33 0.33];
figure('Units', 'centimeters', 'Position', [2 2 12 7.6]);
h1 = semilogx(Dfine, R0f, '-', 'Color', blue, 'LineWidth', 2); hold on;
plot([1e-5 1e2], [Rmax Rmax], '--', 'Color', grey, 'LineWidth', 1);
plot([1e-5 1e2], [Rmin Rmin], '--', 'Color', grey, 'LineWidth', 1);
h2 = plot([1e-5 1e2], [Rlim Rlim], ':', 'Color', [0.2 0.2 0.2], 'LineWidth', 1.5);
h3 = semilogx(Dh(2:end), R0p(2:end), 's-.', 'Color', orange, 'MarkerFaceColor', orange, ...
              'MarkerSize', 4, 'LineWidth', 1.5);
text(1.3e-5, Rmax - 0.2,  ['$\max_i \mathcal{R}_i$ (' S.names{imax} ')'], 'Interpreter', 'latex', 'FontSize', 8);
text(1.3e-5, Rmin + 0.08, ['$\min_i \mathcal{R}_i$ (' S.names{imin} ')'], 'Interpreter', 'latex', 'FontSize', 8);
xlim([1e-5 1e2]); ylim([3.5 7.0]); box off; set(gca, 'YGrid', 'on', 'FontSize', 9);
xlabel('Human diffusion coefficient $D_h$ (day$^{-1}$)', 'Interpreter', 'latex');
ylabel('$\mathcal{R}_0$', 'Interpreter', 'latex');
lg = legend([h1 h2 h3], {'Autonomous $\mathcal{R}_0$ (mean climate)', ...
        'Limit $D_h\to\infty$ (population-weighted)', ...
        'Periodic $\mathcal{R}_0$ (climatological year)'}, ...
       'Interpreter', 'latex', 'Location', 'southwest', 'Box', 'off', 'FontSize', 7.5);
ap = get(gca, 'Position'); lp = get(lg, 'Position');     % lift legend above the min R_i line
set(lg, 'Position', [ap(1) + 0.01, ap(2) + 0.19*ap(4), lp(3), lp(4)]);
save_fig(gcf, 'Fig2', {'pdf', 'eps', 'png'});           % Fig2.pdf / .eps / .png
