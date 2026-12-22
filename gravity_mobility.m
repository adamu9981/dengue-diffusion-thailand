function [m, Lap] = gravity_mobility(P, ell, theta)
%GRAVITY_MOBILITY  Gravity-type connectivity and the movement Laplacian.
%   m(i,j) = P_j * ell_ij^(-theta) / Z,  i ~= j,
%   Z = max_i sum_j P_j ell_ij^(-theta), so the largest per-capita
%   departure rate equals D_h when multiplied by the diffusion coefficient.
%
%   This choice satisfies detailed balance, m(i,j)*P_i = m(j,i)*P_j, so the
%   census populations P are stationary under movement alone.
%
%   Lap(i,i) = sum_j m(i,j),  Lap(i,j) = -m(j,i).  The movement term for any
%   human compartment X is  -D * Lap * X  (column sums of Lap are zero).

n = numel(P);
m = zeros(n);
for i = 1:n
    for j = 1:n
        if i ~= j
            m(i,j) = P(j) * ell(i,j)^(-theta);
        end
    end
end
m = m / max(sum(m, 2));
Lap = diag(sum(m, 2)) - m.';
end
