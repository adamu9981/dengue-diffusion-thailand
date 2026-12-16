function par = default_params(S)
%DEFAULT_PARAMS  Baseline parameter values (per day).
%   Human parameters are replaced relative to the anchor paper, whose
%   values (d_h = 0.015, gamma = 0.0114, d = 0.369 per day) imply a
%   67-day lifespan, an 88-day infectious period and a very high fatality.
%   Values marked ESTIMATE are fitted; the others are fixed or literature.

n = S.n;
% --- humans ---
par.muh   = 1/(76*365);  % natural death; set from Thai life expectancy (NSO/World Bank)
par.Lam   = par.muh * S.P;  % recruitment keeps census population stationary
par.gam   = 1/5;         % recovery; infectious period ~4-7 days
par.delta = 1e-5;        % disease-induced death (small; CFR ~0.1% of cases)
par.b     = 0.3;         % treatment efficacy (anchor)
par.u1    = 0;           % treatment control (anchor's u1), off at baseline
% --- transmission ---
% biting rate a(T) and incubation rate PDR(T) are temperature dependent
% (Mordecai et al. 2017) and computed in entomology.m
par.omega = 1/365;       % ESTIMATE: waning of (cross-)immunity, R -> S
par.bh    = 0.35;        % mosquito-to-human transmission prob. (anchor beta_h)
par.psi   = 0.5;         % human-to-mosquito transmission prob.
% --- mosquito (anchor) ---
par.eps   = 0.6;         % egg-to-larva production capacity
par.sig   = 0.5;         % female fraction
par.c     = 0.3;         % effectiveness of vector control
par.u2    = zeros(n,1);  % vector control intensity per patch (baseline off)
par.u2fun = [];          % optional handle u2 = f(t, state) for triggered control
% --- larval habitat (saturating antecedent rainfall) ---
par.win   = 14;          % rainfall window (days)
par.Rhalf = 1.0;         % ESTIMATE: half-saturation rainfall (mm/day)
par.k0    = 0.1;         % dry-season habitat fraction (stored water)
par.kbar  = 2*ones(n,1); % ESTIMATE: larval habitat per person, per patch
% --- spatial layer (NEW) ---
par.theta = 2.0;         % gravity distance exponent (fix or profile)
par.Dh    = 0.01;        % ESTIMATE: human diffusion coefficient (max departure rate/day)
par.kappa = 0.5;         % relative mobility of infectious humans (0..1)
% --- importation (NEW) ---
par.eta   = zeros(n,3);  % ESTIMATE: cross-border exposure, patch x country
par.Jfun  = @(t) demo_neighbour_incidence(t);  % 3x1 per-capita daily incidence
% --- observation ---
par.rho   = 0.01;        % ESTIMATE: reporting ratio (reported / infections)
par.nbk   = 10;          % ESTIMATE: negative-binomial dispersion
end

function J = demo_neighbour_incidence(t)
% Placeholder for Laos, Cambodia, Myanmar incidence (replace with
% OpenDengue / national data interpolated to day t).
J = 0.5e-4 * (1 + cos(2*pi*(t - 170)/365))/2 * ones(3,1);
end
