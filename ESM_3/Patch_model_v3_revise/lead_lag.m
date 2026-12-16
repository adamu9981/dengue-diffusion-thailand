function [bestLag, bestCorr, nLead, nLag] = lead_lag(Y, maxLag, thr)
%LEAD_LAG  Lagged cross-correlation between patch series, as in
%   Steindorf et al. (2026), so the same statistic can be computed on
%   observed and simulated monthly incidence.
%   Y: n x M monthly incidence (per 100,000).  Positive bestLag(i,j) = k
%   means patch i's series leads patch j's by k months.
%   nLead(i): number of patches that i leads with correlation >= thr;
%   nLag(i):  number of patches that i lags with correlation >= thr.

if nargin < 2, maxLag = 10; end
if nargin < 3, thr = 0.7; end
n = size(Y,1); M = size(Y,2);
Z = (Y - mean(Y,2)) ./ std(Y,0,2);
bestLag = zeros(n); bestCorr = zeros(n);
for i = 1:n
    for j = 1:n
        best = -Inf; bl = 0;
        for k = -maxLag:maxLag
            if k >= 0
                a = Z(i, 1:M-k); b = Z(j, 1+k:M);
            else
                a = Z(i, 1-k:M); b = Z(j, 1:M+k);
            end
            r = sum(a.*b) / (M - 1);   % 'coeff'-type normalisation, as xcorr
            if r > best, best = r; bl = k; end
        end
        bestLag(i,j) = bl; bestCorr(i,j) = best;
    end
end
strong = bestCorr >= thr & ~eye(n);
nLead = sum(strong & bestLag > 0, 2);
nLag  = sum(strong & bestLag < 0, 2);
end
