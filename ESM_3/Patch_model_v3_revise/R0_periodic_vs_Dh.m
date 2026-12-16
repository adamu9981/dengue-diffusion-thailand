%% R0_PERIODIC_VS_DH  Periodic basic reproduction number against human diffusion
%  Wang-Zhao R0 of the climatological year for the fitted model H0 at
%  several values of the diffusion coefficient D_h (kappa = 0.5), as shown
%  by the squares in Fig. 2 of the main text, together with the autonomous
%  (mean-climate) R0 of Theorem 3.4.
%
%  Expected periodic R0 (Python run used in the paper):
%    D_h = 0: 6.65 | 1e-3: 6.65 | 1e-2: 6.60 | 0.1: 6.31 | 1: 5.91 | 10: 5.70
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

figure('Position', [100 100 560 360]);
semilogx(Dh(2:end), R0a(2:end), '-', 'LineWidth', 2); hold on;
semilogx(Dh(2:end), R0p(2:end), 's-.', 'LineWidth', 1.5);
xlabel('Human diffusion coefficient D_h (per day)'); ylabel('R_0'); box off;
legend({'Autonomous R_0 (mean climate)', 'Periodic R_0 (climatological year)'}, 'Location', 'southwest');
exportgraphics(gcf, 'fig_R0_vs_Dh_matlab.png', 'Resolution', 200);
