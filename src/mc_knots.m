function knots = mc_knots(m, k)
% MC_KNOTS  Knot placement from McCulloch (1975), Appendix A.
% Written by Peter Ngaba.
%
%   knots = mc_knots(m)      uses k = max(3, round(sqrt(n)))
%   knots = mc_knots(m, k)   uses the k you give
%
%   m      maturities in years, n >= 4 positive values, any order
%   k      number of basis functions, an integer with 3 <= k < n
%   knots  1-by-(k-1), from 0 to max(m)
%
% Interior knots are interpolated between sorted maturities so that about the
% same number of bonds falls between each pair of knots.

m = sort(m(:));
n = numel(m);
assert(n >= 4 && isreal(m) && all(isfinite(m)) && all(m > 0), ...
    'mc_knots: need at least 4 maturities, all finite and positive.');

if nargin < 2
    k = max(3, round(sqrt(n)));
end
assert(isscalar(k) && isreal(k) && k == floor(k) && k >= 3 && k < n, ...
    'mc_knots: k must be an integer with 3 <= k < n.');

knots = zeros(1, k - 1);   % the first knot stays at 0
knots(end) = m(end);

for j = 2:(k - 2)
    % 3 <= k < n gives 1 < pos < n, so h and h+1 are always valid indices.
    pos = (j - 1) * n / (k - 2);
    h = floor(pos);
    theta = pos - h;
    knots(j) = m(h) + theta * (m(h + 1) - m(h));
end

if any(diff(knots) <= 0)
    error('mc_knots:repeatedKnot', ...
        'Repeated maturities produced a repeated knot. Try a smaller k.');
end

end
