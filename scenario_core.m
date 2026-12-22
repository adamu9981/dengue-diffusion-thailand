function T = scenario_core(S, C, Y, edges, par, th, Dh, ubar, W)
%SCENARIO_CORE  Vector-control allocation and timing scenarios, 2013-2022,
%   on a fitted seasonal-profile model (theta th, H0 layout).
%   Same budget in every scenario: ubar person-days of control per person
%   per year (year-round), or the same amount concentrated in W days a year.
%   Triggers use the OBSERVED monthly data: control starts on the first day
%   of the month after the sentinel's monthly incidence first exceeds its
%   2003-2012 average (searching Feb-Aug; otherwise start 1 Sept), so the
%   2013-2022 evaluation is out of sample and every campaign ends in its year.
%   Output: struct with fields Scenario (names) and AvertedPct (reported
%   cases averted nationally, %).

n = S.n; P = S.P(:); BY = C.burninDays/365;
par.kbar = exp(th(1:n)); rho = exp(th(n+1:2*n));
par.omega = exp(th(2*n+2)); par.Rhalf = exp(th(2*n+3));
par.eta = zeros(n,1); par.Dh = Dh;
E = entomology(C, P, par);
nd = size(C.T, 2);
g.BY = BY; g.n = n; g.P = P; g.nd = nd; g.W = W;
g.w0 = day_of(g, 2013, 1); g.years = 2013:2022; g.budget = ubar*365*sum(P);

popw = P/sum(P);
burden = sum(Y(:, 1:120), 2)/sum(sum(Y(:, 1:120)));   % out of sample: 2003-2012 only
borderw = zeros(n,1); borderw([4 5]) = P([4 5])/sum(P([4 5]));
inc = Y ./ P * 1e5;
natInc = sum(Y([1 2 3 5 6], :), 1) / sum(P([1 2 3 5 6])) * 1e5;
cal = @(m) arrayfun(@(y) day_of(g, y, m), g.years);
mon = {'Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec'};

sc = {};
sc(end+1,:) = {'Year-round uniform',             year_round(g, popw)};
sc(end+1,:) = {'Year-round burden-weighted',     year_round(g, burden)};
sc(end+1,:) = {'Year-round border-only',         year_round(g, borderw)};
for m = 2:9
    sc(end+1,:) = {['Calendar seasonal from 1 ' mon{m}], seasonal(g, cal(m), popw)}; %#ok<AGROW>
end
sc(end+1,:) = {'Triggered by national (rest) data', seasonal(g, trigger_starts(g, natInc), popw)};
sc(end+1,:) = {'Triggered by NE-Laos border data',  seasonal(g, trigger_starts(g, inc(4,:)), popw)};
sc(end+1,:) = {'Triggered by Central data',         seasonal(g, trigger_starts(g, inc(2,:)), popw)};
sc(end+1,:) = {'Seasonal from 1 May, burden-weighted', seasonal(g, cal(5), burden)};
sc(end+1,:) = {'Seasonal from 1 May, border-only',     seasonal(g, cal(5), borderw)};

base = reported_total(S, E, par, edges, rho, zeros(n, nd));
averted = zeros(size(sc,1), 1);
for q = 1:size(sc,1)
    averted(q) = 100*(1 - reported_total(S, E, par, edges, rho, sc{q,2})/base);
end
T.Scenario = sc(:,1); T.AvertedPct = averted;
end

function d = day_of(g, y, m)
d = 365*g.BY + (datenum(y, m, 1) - datenum(2003, 1, 1));
end

function tot = reported_total(S, E, par, edges, rho, U)
Zm = fast_sim(S, E, par, edges, [], U);
rep = rho .* Zm;
tot = sum(sum(rep(:, 121:end)));              % 2013-2022 = months 121-240
end

function U = year_round(g, w)
U = zeros(g.n, g.nd);
for i = 1:g.n
    if w(i) > 0, U(i, g.w0+1:end) = min(g.budget*w(i)/(365*g.P(i)), 1); end
end
end

function U = seasonal(g, starts, w)
U = zeros(g.n, g.nd);
for q = 1:numel(starts)
    for i = 1:g.n
        if w(i) > 0, U(i, starts(q)+1:starts(q)+g.W) = min(g.budget*w(i)/(g.W*g.P(i)), 1); end
    end
end
end

function st = trigger_starts(g, ser)
thr = mean(ser(1:120)); st = zeros(1, numel(g.years));   % threshold from 2003-2012 only
for q = 1:numel(g.years)
    yi = g.years(q) - 2003; row = ser(12*yi+1:12*yi+12);
    mc = find(row(2:8) > thr, 1) + 1;             % crossing month (Feb-Aug)
    if isempty(mc), mc = 8; end
    st(q) = day_of(g, g.years(q), min(mc + 1, 12));
end
end
