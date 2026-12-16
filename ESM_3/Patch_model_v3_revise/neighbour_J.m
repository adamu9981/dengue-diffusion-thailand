function J = neighbour_J(csvFile, C)
%NEIGHBOUR_J  Daily per-capita reported incidence of a neighbouring country
%   on the model clock (burn-in + 2003-2022 + padding), from the monthly
%   series built from OpenDengue (laos_monthly_2002_2022.csv,
%   cambodia_monthly_2003_2022.csv; columns Year, Month, cases, pop).
%   Months without data take that calendar month's mean; the burn-in uses
%   the mean seasonal year.

T = readtable(csvFile);
T.inc = T.cases ./ T.pop;
days = (datetime(2003,1,1):datetime(2022,12,31)).';
yy = year(days); mm = month(days); nd = numel(days);
monthMean = accumarray(T.Month, T.inc, [12 1], @mean);
inc = nan(nd, 1);
[tf, loc] = ismember([yy mm], [T.Year T.Month], 'rows');
inc(tf) = T.inc(loc(tf));
inc(~tf) = monthMean(mm(~tf));
d = inc ./ eomday(yy, mm);                               % per day
doy = min(day(days, 'dayofyear'), 365);
cy = accumarray(doy, d, [365 1], @mean);
burn = C.burninDays / 365;
J = [repmat(cy.', 1, burn), d.'];
J = [J, repmat(J(end), 1, size(C.T, 2) - numel(J))];     % pad to clock length
end
