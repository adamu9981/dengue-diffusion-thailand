%% CLIMATE_COUNTERFACTUALS  What orders the seasonal peaks of the patches?
%  Re-simulates the fitted model H0 after changing one input at a time and
%  reports the circular-mean peak month of each patch (Online Resource 1,
%  Table S2; main text Section 4.3).
%
%  Scenarios
%    1 fitted
%    2 temperature-dependent rates held at each patch's annual mean
%    3 rainfall held at each patch's annual mean
%    4-6 temperature / rainfall / all climate exchanged, Central <-> NE-Laos
%    7 habitat parameter kbar exchanged, Central <-> NE-Laos
%    8 common kbar (geometric mean)
%    9-10 all kbar scaled by 0.5 and 2
%
%  Expected peak months (Python run used in the paper):
%    fitted          7.21 8.63 7.31 6.83 7.49 7.26
%    swap climate    7.21 8.86 7.31 6.35 7.49 7.26
%    swap kbar       7.21 6.35 7.31 8.86 7.49 7.26
%  Run time: about 10 simulations, under a minute.

clear; clc;
[S, C, Y, edges] = load_patch_data('.', 5);
n = S.n;
par = default_params(S);
par.win = 14; par.k0 = 0.1; par.dt = 0.25;

B  = readtable('best_params.csv');
th = B.H0; th = th(~isnan(th));
% fitted parameters as a par struct (profile_nll fills kbar, omega, Rhalf, Dh = 0)
nyr = size(Y, 2) / 12;
lobs = log(squeeze(mean(reshape(Y, n, 12, nyr), 3)));
se_log = readmatrix('se_log.csv');
spec.etaPatches = []; spec.Jmat = zeros(n, size(C.T, 2));
[~, ~, ~, p0] = profile_nll(th, spec, S, C, edges, lobs, se_log, par);

phaseOf = @(Zm) mod(angle(sum(Zm .* exp(1i*2*pi*mod(0:size(Zm,2)-1, 12)/12), 2)), 2*pi)/(2*pi)*12 + 1;
simPeak = @(E, p) phaseOf(fast_sim(S, E, p, edges, spec.Jmat));

Tfields = {'phi', 'a2', 'da', 'dm', 'a', 'pdr'};    % temperature-driven rates
iC = 2; iL = 4;                                     % Central, NE-Laos border
E0 = entomology(C, S.P, p0);

names = {}; peaks = zeros(0, n);

names{end+1} = 'Fitted'; peaks(end+1, :) = simPeak(E0, p0);

E = E0;                                             % temperature rates at annual mean
for f = Tfields, E.(f{1}) = repmat(mean(E0.(f{1}), 2), 1, size(E0.(f{1}), 2)); end
names{end+1} = 'Temperature-dependent rates at annual mean'; peaks(end+1, :) = simPeak(E, p0);

C1 = C; C1.R = repmat(mean(C.R, 2), 1, size(C.R, 2));   % rainfall at annual mean
names{end+1} = 'Rainfall at annual mean'; peaks(end+1, :) = simPeak(entomology(C1, S.P, p0), p0);

E = E0;                                             % exchange temperature
for f = Tfields, E.(f{1})([iC iL], :) = E0.(f{1})([iL iC], :); end
names{end+1} = 'Temperature exchanged, Central <-> NE-Laos'; peaks(end+1, :) = simPeak(E, p0);

C1 = C; C1.R([iC iL], :) = C.R([iL iC], :);         % exchange rainfall
ER = entomology(C1, S.P, p0);
names{end+1} = 'Rainfall exchanged, Central <-> NE-Laos'; peaks(end+1, :) = simPeak(ER, p0);

E = ER;                                             % exchange all climate
for f = Tfields, E.(f{1})([iC iL], :) = E0.(f{1})([iL iC], :); end
names{end+1} = 'All climate exchanged, Central <-> NE-Laos'; peaks(end+1, :) = simPeak(E, p0);

p = p0; p.kbar([iC iL]) = p0.kbar([iL iC]);         % exchange habitat parameter
names{end+1} = 'kbar exchanged, Central <-> NE-Laos'; peaks(end+1, :) = simPeak(entomology(C, S.P, p), p);

p = p0; p.kbar(:) = exp(mean(log(p0.kbar)));        % common kbar
names{end+1} = 'Common kbar (geometric mean)'; peaks(end+1, :) = simPeak(entomology(C, S.P, p), p);

for s = [0.5 2]
    p = p0; p.kbar = s*p0.kbar;
    names{end+1} = sprintf('All kbar x %.1f', s); peaks(end+1, :) = simPeak(entomology(C, S.P, p), p);
end

fprintf('%-44s %s\n', 'Scenario', strjoin(S.names, ' | '));
for q = 1:numel(names)
    fprintf('%-44s %s\n', names{q}, sprintf('%6.2f ', peaks(q, :)));
end
out = array2table(peaks, 'VariableNames', matlab.lang.makeValidName(S.names), 'RowNames', names);
writetable(out, 'climate_counterfactuals.csv', 'WriteRowNames', true);
