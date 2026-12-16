function [nll, prof, Zm, par] = profile_nll(th, spec, S, C, edges, lobs, se_log, par)
%PROFILE_NLL  Negative log-likelihood of the 2003-2022 average seasonal
%   profile (72 points: 6 patches x 12 months).
%   th   = [log kbar(6); log rho(6); log tau; log omega; log Rhalf; log eta(spec.etaPatches)]
%   spec : .etaPatches (patch indices receiving importation, may be empty)
%          .Jmat (n x days importation driver, see neighbour_J)
%   Likelihood: log(observed mean) ~ Normal(log(model mean), se_log^2 + tau^2),
%   with se_log from bootstrapping years (se_log.csv).

n = S.n; th = th(:);
par.kbar  = exp(th(1:n));
rho       = exp(th(n+1:2*n));
tau       = exp(th(2*n+1));
par.omega = exp(th(2*n+2));
par.Rhalf = exp(th(2*n+3));
par.Dh = 0;
par.eta = zeros(n, 1);
if ~isempty(spec.etaPatches), par.eta(spec.etaPatches) = exp(th(2*n+4:end)); end
par.rho = rho; par.tau = tau;

E  = entomology(C, S.P, par);
Zm = fast_sim(S, E, par, edges, spec.Jmat);
nyr = size(Zm, 2) / 12;
prof = rho .* squeeze(mean(reshape(Zm, n, 12, nyr), 3));   % n x 12 reported cases
if any(~isfinite(prof(:))) || any(prof(:) <= 0), nll = 1e9; return; end
s2 = se_log.^2 + tau^2;
r = lobs - log(prof);
nll = 0.5*sum(r(:).^2 ./ s2(:) + log(2*pi*s2(:)));
end
