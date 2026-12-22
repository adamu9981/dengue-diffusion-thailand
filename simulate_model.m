function out = simulate_model(S, C, par, tspan, x0)
%SIMULATE_MODEL  Integrate the patch model and return daily outputs.
%   out.t (days), out.X (state, nstate x nt), out.inc (n x nt-1 daily
%   infections), out.Lap, out.m.

n = S.n;
E = entomology(C, S.P, par);
[m, Lap] = gravity_mobility(S.P, S.ell, par.theta);

if nargin < 5 || isempty(x0)
    Sh0 = 0.3*S.P; Ih0 = 1e-5*S.P; Rh0 = S.P - Sh0 - Ih0;
    x0 = [Sh0; Ih0; Rh0; 0.5*E.K(:,1); 1.0*S.P; zeros(n,1); 1e-4*S.P; zeros(n,1)];
end
if nargin < 4 || isempty(tspan), tspan = [0, C.t(end) - 1]; end

tt = tspan(1):1:tspan(2);
opts = odeset('RelTol', 1e-6, 'AbsTol', 1e-3, 'NonNegative', 1:8*n);
[t, X] = ode15s(@(t,x) dengue_patch_rhs(t, x, par, E, Lap), tt, x0, opts);

out.t = t.'; out.X = X.';
Z = out.X(7*n+1:8*n, :);
out.inc = diff(Z, 1, 2);       % daily new infections per patch
out.m = m; out.Lap = Lap; out.E = E;
end
