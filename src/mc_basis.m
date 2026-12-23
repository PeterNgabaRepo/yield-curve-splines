function [B, B1, B2, F] = mc_basis(t, knots)
% MC_BASIS  Cubic spline basis from McCulloch (1975), Appendix A.
% Written by Peter Ngaba from the paper's piecewise definition.
%
%   [B, B1, B2, F] = mc_basis(t, knots)
%
%   t      times in years, from 0 to the last knot (N values)
%   knots  strictly increasing knot times in years, knots(1) = 0 (k-1 values)
%
%   B      N-by-k, basis functions f_j(t)
%   B1     N-by-k, first derivatives f_j'(t)
%   B2     N-by-k, second derivatives f_j''(t)
%   F      N-by-k, integrals of f_j from 0 to t
%
% The discount function is D(t) = 1 + B*a. Every f_j(0) = 0, so D(0) = 1.
%
% For j < k, the second derivative of f_j is a "tent": 0 at d_{j-1}, up to 1
% at d_j, back to 0 at d_{j+1}. Integrating twice gives the pieces below.
% Column k is simply f_k(t) = t.

t = t(:);
knots = knots(:)';
assert(isreal(t) && all(isfinite(t)) && all(t >= 0), ...
    'mc_basis: t must be real, finite and >= 0.');
assert(numel(knots) >= 2 && isreal(knots) && all(isfinite(knots)) ...
    && knots(1) == 0 && all(diff(knots) > 0), ...
    'mc_basis: knots must start at 0 and be strictly increasing.');

% No extrapolation: a small tolerance covers floating-point rounding only.
tol = 64 * eps(max(1, knots(end)));
assert(all(t <= knots(end) + tol), 'mc_basis: t is past the last knot.');
t = min(t, knots(end));

k = numel(knots) + 1;
B  = zeros(numel(t), k);
B1 = zeros(numel(t), k);
B2 = zeros(numel(t), k);
F  = zeros(numel(t), k);

for j = 1:(k - 1)
    d_prev = knots(max(j - 1, 1));      % d_{j-1}, with d_0 = d_1 = 0
    d_j    = knots(j);
    d_next = knots(min(j + 1, k - 1));  % d_{j+1}, with d_k = d_{k-1}
    c = d_j - d_prev;                   % width of the rising side
    g = d_next - d_j;                   % width of the falling side

    % Rising side, d_{j-1} <= t < d_j. Empty when j = 1 (c = 0).
    in = t >= d_prev & t < d_j;
    x = t(in) - d_prev;
    B(in, j)  = x.^3 / (6*c);
    B1(in, j) = x.^2 / (2*c);
    B2(in, j) = x / c;
    F(in, j)  = x.^4 / (24*c);

    % Falling side, d_j <= t < d_{j+1}. Empty when j = k-1 (g = 0).
    % c^3/24 is the area already collected on the rising side.
    in = t >= d_j & t < d_next;
    e = t(in) - d_j;
    B(in, j)  = c^2/6 + c*e/2 + e.^2/2 - e.^3/(6*g);
    B1(in, j) = c/2 + e - e.^2/(2*g);
    B2(in, j) = 1 - e / g;
    F(in, j)  = c^3/24 + c^2*e/6 + c*e.^2/4 + e.^3/6 - e.^4/(24*g);

    % Straight line, t >= d_{j+1}.
    % area_next is the area already collected on both sides of the tent.
    in = t >= d_next;
    r = t(in) - d_next;
    value_next = (c + g) * (c + 2*g) / 6;
    slope      = (c + g) / 2;
    area_next  = c^3/24 + c^2*g/6 + c*g^2/4 + g^3/8;
    B(in, j)  = value_next + slope*r;
    B1(in, j) = slope;
    F(in, j)  = area_next + value_next*r + slope*r.^2/2;
end

% The last tent peaks at the last knot.
B2(t == knots(end), k - 1) = 1;

B(:, k)  = t;
B1(:, k) = 1;
F(:, k)  = t.^2 / 2;

end
