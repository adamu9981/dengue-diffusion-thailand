function [R0p, Smstar] = R0_periodic(S, par, Cclim)
%R0_PERIODIC  Basic reproduction number for the climatological year
%   (Wang & Zhao, 2008): R0 is the unique r > 0 such that the monodromy
%   matrix of  y' = (F(t)/r - V(t)) y  over one year has spectral radius 1,
%   with y = (I_h, E_m, I_m).
%   Cclim: struct with T, R, H (n x 365), one climatological year.

n = S.n; w = 365;
C.T = repmat(Cclim.T, 1, 12); C.R = repmat(Cclim.R, 1, 12);
C.H = repmat(Cclim.H, 1, 12); C.t = 0:(size(C.T,2) - 1);
E = entomology(C, S.P, par);
[~, Lap] = gravity_mobility(S.P, S.ell, par.theta);
u2 = par.u2(:);
ip = @(X, t) X(:, min(floor(t)+1, size(X,2)-1))*(1 - (t - floor(t))) + ...
             X(:, min(floor(t)+2, size(X,2)))*(t - floor(t));

% periodic disease-free mosquito state: aquatic A and adults M
mosq = @(t, y) [par.eps*ip(E.phi,t).*(1 - y(1:n)./ip(E.K,t)).*y(n+1:2*n) ...
                - (ip(E.a2,t) + par.c*u2 + ip(E.da,t)).*y(1:n);
                par.sig*ip(E.a2,t).*y(1:n) - (par.c*u2 + ip(E.dm,t)).*y(n+1:2*n)];
[~, Y] = ode45(mosq, [0, 10*w], [0.5*E.K(:,1); S.P]);
[tt, Y] = ode45(mosq, 10*w:1:11*w, Y(end,:).');
Smstar = Y(:, n+1:2*n).';
tloc = tt - 10*w;

g  = par.gam + par.b*par.u1 + par.delta + par.muh;
Vh = g*eye(n) + par.kappa*par.Dh*Lap;
Sm = @(t) interp1(tloc, Smstar.', t).';
A = @(t, r) [ -Vh,                                   zeros(n), diag(ip(E.a,10*w+t)*par.bh)/r;
              diag(ip(E.a,10*w+t)*par.psi.*Sm(t)./S.P)/r, -diag(ip(E.pdr,10*w+t) + par.c*u2 + ip(E.dm,10*w+t)), zeros(n);
              zeros(n), diag(ip(E.pdr,10*w+t)), -diag(par.c*u2 + ip(E.dm,10*w+t)) ];
specrad = @(r) max(abs(eig(monodromy(@(t) A(t, r), 3*n, w))));

lo = 0.1; hi = 50;           % R0 assumed in [0.1, 50]
for it = 1:50
    mid = sqrt(lo*hi);
    if specrad(mid) > 1, lo = mid; else, hi = mid; end
end
R0p = sqrt(lo*hi);
end

function Phi = monodromy(Afun, d, w)
odefun = @(t, y) reshape(Afun(t)*reshape(y, d, d), [], 1);
[~, Y] = ode45(odefun, [0 w], reshape(eye(d), [], 1), ...
               odeset('RelTol', 1e-8, 'AbsTol', 1e-10));
Phi = reshape(Y(end,:), d, d);
end
