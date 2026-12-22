function [S, C, Y, edges] = load_patch_data(dataDir, burninYears)
%LOAD_PATCH_DATA  Build the six-patch inputs from the health-region data
%   (Suttirat et al. 2026, aggregated to 13 health regions; TerraClimate
%   climate, population-weighted), for use with simulate_model and
%   fit_hypothesis.
%
%   Patches (health regions):
%     1 North (HR1, HR2)            2 Central (HR3, HR4, HR5, HR13 Bangkok)
%     3 NE interior (HR7, HR9)      4 NE-Laos border (HR8, HR10)
%     5 East-Cambodia border (HR6)  6 South (HR11, HR12)
%
%   Outputs
%     S      patch struct (names, P, lat, lon, ell, borderMask, isBorder)
%     C      daily climate struct (T, R, H as n x days), burn-in prepended
%     Y      n x 240 monthly reported cases, Jan 2003 - Dec 2022
%     edges  1 x 241 day indices of month boundaries on the C.t clock

if nargin < 1, dataDir = '.'; end
if nargin < 2, burninYears = 5; end

M    = readtable(fullfile(dataDir, 'patch_monthly_2003_2022.csv'));
info = readtable(fullfile(dataDir, 'patch_info.csv'));
n = height(info);
M = sortrows(M, {'Year','Month','patch'});
nm = height(M) / n;                          % 240 months

S.names = info.name.';  S.n = n;
S.lat = info.lat;  S.lon = info.lon;  S.P = info.mean_pop;
S.ell = zeros(n);
for i = 1:n
    for j = 1:n
        S.ell(i,j) = hav(S.lat(i), S.lon(i), S.lat(j), S.lon(j));
    end
end
S.countries = {'Laos','Cambodia','Myanmar'};
S.borderMask = zeros(n, 3);
S.borderMask(4, [1 2]) = 1;   % NE-Laos border (HR8, HR10): Laos; HR10 also borders Cambodia
S.borderMask(5, 2) = 1;       % East (HR6): Cambodia
% Robustness: S.borderMask(1,[1 3]) = 1 (North borders Laos and Myanmar);
%             S.borderMask(3,2) = 1   (HR9 Buriram/Surin border Cambodia)
S.isBorder = any(S.borderMask, 2);

reshapeVar = @(v) reshape(M.(v), n, nm);    % rows sorted by month, then patch
Y   = reshapeVar('cases');
Tm  = reshapeVar('T');  Rm = reshapeVar('rain_mm_day');  Hm = reshapeVar('RH');

% monthly -> daily by linear interpolation between mid-month points
d0 = datetime(2003,1,1);  d1 = datetime(2022,12,31);
days = d0:d1;  nd = numel(days);
mStart = datetime(2003,1,1) + calmonths(0:nm-1);
mid = days(1) + (daysact_local(d0, mStart) + daysInMonthVec(mStart)/2);
tMid = daysact_local(d0, mid);  tDay = 0:nd-1;
interpRow = @(X) fillmissing(interp1(tMid, X.', tDay, 'linear'), 'nearest').';   % flat beyond first/last mid-month
T = interpRow(Tm);  R = max(interpRow(Rm), 0);  H = min(max(interpRow(Hm), 0), 100);

% climatological year for the burn-in
doy = min(day(days, 'dayofyear'), 365);
clim = @(X) cell2mat(arrayfun(@(k) mean(X(:, doy == k), 2), 1:365, 'UniformOutput', false));
Tc = clim(T); Rc = clim(R); Hc = clim(H);

C.T = [repmat(Tc, 1, burninYears), T];
C.R = [repmat(Rc, 1, burninYears), R];
C.H = [repmat(Hc, 1, burninYears), H];
% pad two days so the integrator can reach the last month boundary
C.T = [C.T, C.T(:,end), C.T(:,end)]; C.R = [C.R, C.R(:,end), C.R(:,end)];
C.H = [C.H, C.H(:,end), C.H(:,end)];
C.t = 0:(size(C.T,2) - 1);  C.n = n;
C.burninDays = 365*burninYears;
C.climYear.T = Tc; C.climYear.R = Rc; C.climYear.H = Hc;

monthStartDay = daysact_local(d0, mStart);
edges = C.burninDays + [monthStartDay, nd];
end

function d = daysact_local(a, b)
d = days(b - a);
end

function v = daysInMonthVec(m)
v = eomday(year(m), month(m));
end

function d = hav(lat1, lon1, lat2, lon2)
p1 = deg2rad(lat1); p2 = deg2rad(lat2);
h = sin((p2-p1)/2)^2 + cos(p1)*cos(p2)*sin(deg2rad(lon2-lon1)/2)^2;
d = 2*6371*asin(sqrt(h));
end
