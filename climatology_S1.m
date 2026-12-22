function [Tm, Rm, Gm] = climatology_S1(C, edges, Rhalf, k0)
%CLIMATOLOGY_S1  Monthly climatology of the six patches, 2003-2022
%   (data used for Fig. S1 of Online Resource 1).
%   C, edges : from load_patch_data;  Rhalf : fitted half-saturation
%   rainfall (mm/day);  k0 : dry-season habitat fraction (0.1).
%   Tm, Rm : n x 12 mean daily temperature (deg C) and rainfall (mm/day)
%            by calendar month, averaged over the 2003-2022 data days
%   Gm     : n x 12 habitat fraction k0 + (1-k0) Rm./(Rm + Rhalf)

nd   = edges(end) - C.burninDays;              % number of data days
cols = C.burninDays + (1:nd);                  % data part of the climate arrays
dv   = datevec(datenum(2003, 1, 1) + (0:nd-1));
mon  = dv(:, 2).';
n = size(C.T, 1);
Tm = zeros(n, 12); Rm = zeros(n, 12);
for m = 1:12
    Tm(:, m) = mean(C.T(:, cols(mon == m)), 2);
    Rm(:, m) = mean(C.R(:, cols(mon == m)), 2);
end
Gm = k0 + (1 - k0) * Rm ./ (Rm + Rhalf);
end
