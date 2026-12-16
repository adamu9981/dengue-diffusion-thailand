function dx = dengue_patch_rhs(t, x, par, E, Lap)
%DENGUE_PATCH_RHS  Climate-driven dengue metapopulation model (v2) with
%   human diffusion, waning immunity, extrinsic incubation and
%   cross-border importation.
%   State x = [S_h; I_h; R_h; A_m; S_m; E_m; I_m; Z], each block n x 1;
%   Z is cumulative human infections (for incidence / fitting).

n = numel(par.Lam);
x  = max(x, 0);
Sh = x(1:n);        Ih = x(n+1:2*n);    Rh = x(2*n+1:3*n);
Am = x(3*n+1:4*n);  Sm = x(4*n+1:5*n);  Em = x(5*n+1:6*n);  Im = x(6*n+1:7*n);
Nh = Sh + Ih + Rh;

% climate-driven rates at time t (linear interpolation in days)
k  = min(floor(t) + 1, numel(E.t) - 1); f = t - (k - 1);
ip = @(X) X(:,k)*(1 - f) + X(:,k+1)*f;
phi = ip(E.phi); a2 = ip(E.a2); da = ip(E.da); dm = ip(E.dm);
K = ip(E.K); a = ip(E.a); pdr = ip(E.pdr);

if isempty(par.u2fun), u2 = par.u2; else, u2 = par.u2fun(t, x); end
g  = par.gam + par.b*par.u1;
km = par.c*u2 + dm;

lamH = a*par.bh.*Im ./ Nh;              % per-capita force on humans
lamM = a*par.psi.*Ih ./ Nh;             % per-capita force on mosquitoes
iota = par.eta * par.Jfun(t);           % importation (n x 1)
mv = @(X, D) -D*(Lap*X);                % human diffusion

dSh = par.Lam - (lamH + iota).*Sh - par.muh*Sh + par.omega*Rh + mv(Sh, par.Dh);
dIh = (lamH + iota).*Sh - (g + par.delta + par.muh)*Ih + mv(Ih, par.kappa*par.Dh);
dRh = g*Ih - (par.muh + par.omega)*Rh + mv(Rh, par.Dh);
dAm = par.eps*phi.*(1 - Am./K).*(Sm + Em + Im) - (a2 + par.c*u2 + da).*Am;
dSm = par.sig*a2.*Am - lamM.*Sm - km.*Sm;
dEm = lamM.*Sm - (pdr + km).*Em;
dIm = pdr.*Em - km.*Im;
dZ  = (lamH + iota).*Sh;

dx = [dSh; dIh; dRh; dAm; dSm; dEm; dIm; dZ];
end
