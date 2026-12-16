function E = entomology(C, P, par)
%ENTOMOLOGY  Climate-driven entomological rates per patch and day (v2).
%   Temperature (from the anchor model, Yang et al. 2009 polynomials):
%     phi(T) egg laying, alpha2(T) aquatic development, d_a(T) aquatic
%     mortality, d_m(T) adult mortality.
%   Temperature (added, Mordecai et al. 2017, Aedes aegypti Briere fits):
%     a(T) biting rate, PDR(T) parasite development rate (1/EIP).
%   Rainfall (revised): larval habitat follows antecedent rainfall with a
%   saturating response,
%     K_i(t) = kbar_i P_i [k0 + (1-k0) Rbar_i/(Rbar_i + Rhalf)],
%   where Rbar_i is mean rainfall over the previous par.win days.
%   The anchor's water balance was replaced: with Thai climate it makes
%   habitat track cumulative rain, peaking in Sept-Oct, two to three months
%   after the observed dengue peak.

Tc = min(max(C.T, 15), 35);
pv = @(c, X) polyval(fliplr(c), X);
cT.phi = [-5.400, 1.800, -2.124e-1, 1.015e-2, -1.515e-4];
cT.da  = [ 2.130, -3.797e-1, 2.457e-2, -6.778e-4, 6.794e-6];
cT.dm  = [ 8.692e-1, -1.590e-1, 1.116e-2, -3.408e-4, 3.809e-6];
cT.a2  = [ 1.310e-1, -5.723e-2, 1.164e-2, -1.341e-3, 8.723e-5, ...
          -3.017e-6, 5.153e-8, -3.420e-10];
E.phi = max(pv(cT.phi, Tc), 0.1);
E.a2  = max(pv(cT.a2,  Tc), 0.01);
E.da  = max(pv(cT.da,  Tc), 0.01);
E.dm  = max(pv(cT.dm,  Tc), 0.01);

% Mordecai et al. (2017) Briere curves
Ta = min(max(C.T, 13.4), 40.0);
E.a   = max(2.02e-4 .* Ta .* (Ta - 13.35) .* sqrt(40.08 - Ta), 0.01);
Tp = min(max(C.T, 10.4), 43.0);
E.pdr = max(1.09e-4 .* Tp .* (Tp - 10.39) .* sqrt(43.05 - Tp), 0.01);

% antecedent rainfall (trailing mean over par.win days)
w = par.win; cs = cumsum(C.R, 2); Rbar = C.R;
Rbar(:, w+1:end) = (cs(:, w+1:end) - cs(:, 1:end-w)) / w;
E.Rbar = Rbar;
E.K = (par.kbar(:) .* P(:)) .* (par.k0 + (1 - par.k0) * Rbar ./ (Rbar + par.Rhalf));
E.t = C.t;
end
