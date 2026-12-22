function [R0, Ri, Q0, K] = R0_autonomous(S, par, ento)
%R0_AUTONOMOUS  Basic reproduction number of the closed (eta = 0) system
%   with constant rates ento.phi, .a2, .da, .dm, .K, .a, .pdr (n x 1 each,
%   e.g. climatological means).
%
%   R0^2 = rho( diag(Ri.^2 * g) * (g*I + kappa*Dh*Lap)^(-1) ),
%   Ri^2 = a^2 bh psi Smstar pdr / (P km (pdr + km) g)   (isolated patch).
%   Theory: min Ri <= R0 <= max Ri.  Waning (omega) does not enter R0.

[~, Lap] = gravity_mobility(S.P, S.ell, par.theta);
u2 = par.u2(:);
g  = par.gam + par.b*par.u1 + par.delta + par.muh;
km = par.c*u2 + ento.dm;
Q0 = par.eps*ento.phi.*par.sig.*ento.a2 ./ (km .* (ento.a2 + par.c*u2 + ento.da));
Astar  = max(ento.K .* (1 - 1./Q0), 0);
Smstar = par.sig*ento.a2.*Astar ./ km;
Ri2 = ento.a.^2*par.bh*par.psi.*Smstar.*ento.pdr ./ (S.P .* km .* (ento.pdr + km) * g);
Ri = sqrt(Ri2);
V = g*eye(S.n) + par.kappa*par.Dh*Lap;
K = diag(Ri2*g) / V;
R0 = sqrt(max(abs(eig(K))));
end
