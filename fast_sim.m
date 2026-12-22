function Zm = fast_sim(S, E, par, edges, Jmat, Umat)
%FAST_SIM  Fast fixed-step simulation of the v2 patch model.
%   Semi-implicit (positivity-preserving) Euler with step par.dt (default
%   0.25 day): each compartment is updated as
%       X_new = (X + dt*gains) / (1 + dt*per-capita losses).
%   Matches the ode15s solution of dengue_patch_rhs.m to within ~1% in
%   monthly incidence and is about 100 times faster, so it is used for
%   fitting and scenarios.
%
%   E     : entomology(C, S.P, par) output (n x days arrays incl. a, pdr, K)
%   edges : day indices of month boundaries (from load_patch_data)
%   Jmat  : n x days per-capita daily incidence seen by each patch's
%           importation term (zeros if none); importation rate = eta .* J
%   Umat  : optional n x days vector-control intensity u(t); adds c*u to
%           aquatic and adult mosquito mortality (c = par.c)
%   Zm    : n x (numel(edges)-1) model infections per month

n = S.n; P = S.P(:);
if ~isfield(par, 'dt'), par.dt = 0.25; end
dt = par.dt; nsub = round(1/dt);
if nargin < 5 || isempty(Jmat), Jmat = zeros(n, size(E.K, 2)); end
if nargin < 6 || isempty(Umat), Umat = zeros(n, size(E.K, 2)); end
[m, ~] = gravity_mobility(P, S.ell, par.theta);
outRate = sum(m, 2);
eta = par.eta(:); if size(par.eta, 2) > 1, eta = sum(par.eta, 2); end

Sh = 0.3*P; Ih = 1e-5*P; Rh = P - Sh - Ih;
Am = 0.5*E.K(:,1); Sm = P; Em = zeros(n,1); Im = 1e-4*P; Z = zeros(n,1);
Zrec = zeros(n, numel(edges)); ei = 1;
tend = edges(end);
for day = 0:tend
    if ei <= numel(edges) && edges(ei) == day, Zrec(:, ei) = Z; ei = ei + 1; end
    if day == tend, break; end
    k = day + 1;                                   % MATLAB column of this day
    for st = 0:nsub-1
        f = st*dt; g0 = 1 - f;
        phi = E.phi(:,k)*g0 + E.phi(:,k+1)*f;  a2 = E.a2(:,k)*g0 + E.a2(:,k+1)*f;
        da  = E.da(:,k)*g0  + E.da(:,k+1)*f;   dm = E.dm(:,k)*g0 + E.dm(:,k+1)*f;
        K   = E.K(:,k)*g0   + E.K(:,k+1)*f;    a  = E.a(:,k)*g0  + E.a(:,k+1)*f;
        pdr = E.pdr(:,k)*g0 + E.pdr(:,k+1)*f;
        cu = par.c*Umat(:,k);
        N = Sh + Ih + Rh;
        lh = a*par.bh.*Im./N + eta.*Jmat(:,k);
        lm = a*par.psi.*Ih./N;
        gS = par.Dh*(m.'*Sh); gI = par.kappa*par.Dh*(m.'*Ih); gR = par.Dh*(m.'*Rh);
        newinf = lh.*Sh;
        M = Sm + Em + Im;
        ShN = (Sh + dt*(par.muh*P + par.omega*Rh + gS)) ./ (1 + dt*(lh + par.muh + par.Dh*outRate));
        IhN = (Ih + dt*(newinf + gI)) ./ (1 + dt*(par.gam + par.muh + par.kappa*par.Dh*outRate));
        RhN = (Rh + dt*(par.gam*Ih + gR)) ./ (1 + dt*(par.muh + par.omega + par.Dh*outRate));
        AmN = (Am + dt*par.eps*phi.*M) ./ (1 + dt*(par.eps*phi.*M./K + a2 + da + cu));
        SmN = (Sm + dt*par.sig*a2.*Am) ./ (1 + dt*(lm + dm + cu));
        EmN = (Em + dt*lm.*Sm) ./ (1 + dt*(pdr + dm + cu));
        ImN = (Im + dt*pdr.*Em) ./ (1 + dt*(dm + cu));
        Z = Z + dt*newinf;
        Sh = ShN; Ih = IhN; Rh = RhN; Am = AmN; Sm = SmN; Em = EmN; Im = ImN;
    end
end
Zm = diff(Zrec, 1, 2);
end
