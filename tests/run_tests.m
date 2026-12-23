% Tests for the basis, the knots and the fit.
% Run from the repo root:  octave-cli tests/run_tests.m
% (or, in MATLAB, run('tests/run_tests.m'))

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src'));

knot_sets = {[0 10], [0 2 5 10], [0 0.3 1 1.5 4 12 30]};

for s = 1:numel(knot_sets)
    knots = knot_sets{s};
    T = knots(end);
    k = numel(knots) + 1;

    % Points inside every interval and at every knot.
    t = [linspace(0, T, 41), knots]';
    [B, B1, B2, F] = mc_basis(t, knots);
    assert(isequal(size(B), [numel(t), k]));

    % 1. f_j(0) = 0 for all j; only f_k has slope at 0.
    [b0, s0, ~, a0] = mc_basis(0, knots);
    assert(all(b0 == 0) && all(a0 == 0));
    assert(isequal(s0, [zeros(1, k-1), 1]));

    % 2. B1 matches central finite differences of B.
    step = 1e-5;
    p = t(t > step & t < T - step);
    [~, slope] = mc_basis(p, knots);
    fd = (mc_basis(p + step, knots) - mc_basis(p - step, knots)) / (2*step);
    err_fd = max(abs(slope(:) - fd(:)));
    assert(err_fd < 1e-4);

    % 3. F matches quadrature of B from 0. Simpson's rule is exact for cubics,
    %    so each knot interval is integrated separately and exactly.
    Q = zeros(size(F));
    for i = 1:numel(t)
        edges = [knots(knots < t(i)), t(i)];
        for q = 1:numel(edges) - 1
            a = edges(q);
            b = edges(q + 1);
            f = mc_basis([a; (a + b)/2; b], knots);
            Q(i, :) = Q(i, :) + (b - a)/6 * (f(1,:) + 4*f(2,:) + f(3,:));
        end
    end
    err_F = max(abs(F(:) - Q(:))) / max(abs(Q(:)));
    assert(err_F < 1e-12);

    % 4. Values, slopes and integrals do not jump at any knot.
    gap = 1e-9;
    [bl, sl, ~, al] = mc_basis(knots(2:end) - gap, knots);
    [br, sr, ~, ar] = mc_basis(knots(2:end), knots);
    jump = max(abs([bl(:) - br(:); sl(:) - sr(:); al(:) - ar(:)]));
    assert(jump < 1e-6);

    % 5. The curvature at the knots is a tent: f_j'' is 1 at knot j and 0 at
    %    the others. Read it from the slope just inside each interval.
    w = 1e-6;
    [~, up] = mc_basis(knots(1:end-1) + w, knots);
    [~, at] = mc_basis(knots(1:end-1), knots);
    curvature = (up - at) / w;
    err_tent = max(max(abs(curvature - eye(k-2, k))));
    assert(err_tent < 1e-4);

    [~, ~, peak] = mc_basis(knots, knots);
    assert(isequal(peak, eye(k-1, k)));

    msg = 'basis, %d knots: fd %.1e, integral %.1e, jump %.1e, tent %.1e\n';
    fprintf(msg, numel(knots), err_fd, err_F, jump, err_tent);
end

% 6. Hand-calculated values: knots [0 2 5 10], f_2 at t = 7.
%    c = 2, g = 3, r = 2: value 5*8/6 + 5/2*2, slope 5/2,
%    integral 8/24 + 12/6 + 18/4 + 27/8 + (20/3)*2 + (5/2)*2^2/2 = 685/24.
[b, d, ~, a] = mc_basis([7; 5], [0 2 5 10]);
assert(abs(b(1, 2) - 35/3) < 1e-12);
assert(abs(d(1, 2) - 5/2) < 1e-12);
assert(abs(a(1, 2) - 685/24) < 1e-12);
assert(abs(b(2, 2) - 20/3) < 1e-12);

% 7. Any cubic with p(0) = 0 on one interval is reproduced exactly.
tt = linspace(0, 10, 25)';
y = 0.4*tt - 0.05*tt.^2 + 0.002*tt.^3;
X = mc_basis(tt, [0 10]);
assert(max(abs(X*(X\y) - y)) < 1e-10);
fprintf('basis, hand values and exact cubic: ok\n');

% 8. More knots bring the fit closer to a known discount curve.
D = exp(-(0.045 - 0.025*exp(-tt/4)) .* tt);
worst = zeros(1, 3);
sizes = [3 6 12];
for i = 1:3
    X = mc_basis(tt, linspace(0, 10, sizes(i) - 1));
    worst(i) = max(abs(1 + X*(X\(D - 1)) - D));
end
assert(all(diff(worst) < 0) && worst(3) < 1e-5);
fprintf('largest discount error with k = 3, 6, 12: %.1e %.1e %.1e\n', worst);

% 9. Knots: hand-calculated. n = 10, k = 5: positions 10/3 and 20/3.
kn = mc_knots(10:-1:1, 5);
assert(max(abs(kn - [0, 10/3, 20/3, 10])) < 1e-12);
assert(isequal(mc_knots([3 1 4 2]), [0 4]));          % k = 3, no interior knots
assert(numel(mc_knots(1:25)) == 4);                   % default k = 5

% 10. Every legal (n, k) works: no index error, right size, starts at 0.
for n = 4:80
    for k = 3:n-1
        kn = mc_knots(1:n, k);
        assert(numel(kn) == k - 1 && kn(1) == 0 && kn(end) == n);
        assert(all(diff(kn) > 0));
        % With maturities 1..n each knot equals its rank position.
        assert(max(abs(kn - [0, (1:k-2) * n/(k-2)])) < 1e-9);
    end
end
fprintf('knots, all n = 4..80 and k = 3..n-1: ok\n');

% 11. Bad input stops with an error.
bad = { @() mc_basis(-1, [0 1]), @() mc_basis(1.1, [0 1]), @() mc_basis(NaN, [0 1]), ...
        @() mc_basis(1, [1 2]),  @() mc_basis(1, [0 2 2]), ...
        @() mc_knots([1 2 NaN 4 5]), @() mc_knots([-1 2 3 4]), ...
        @() mc_knots([1 2 3]), @() mc_knots(1:10, 2), @() mc_knots(1:10, 10), ...
        @() mc_knots(1:10, 4.5), @() mc_knots([1 2 2 2 2 2 2 2 3], 6) };
for i = 1:numel(bad)
    failed = false;
    try
        bad{i}();
    catch
        failed = true;
    end
    assert(failed, 'bad input %d was accepted', i);
end
fprintf('bad input, %d cases rejected: ok\n', numel(bad));

% 12. The fit recovers known coefficients from 12 made-up zero-coupon bonds.
knots = [0 1 2];
m = linspace(0.2, 2, 12)';
times = num2cell(m);
cash = repmat({100}, 12, 1);
truth = [0.006; 0.003; 0.009; -0.05];
fit = mc_fit(times, cash, 100*(1 + mc_basis(m, knots)*truth), knots);
assert(max(abs(fit.a - truth)) < 1e-9 && fit.RMSE < 1e-9);

% 13. The minimum discount check sees a dip between the knots.
assert(abs(mc_min_discount([10; 10; -5], [0 1]) + 0.25) < 1e-10);
fprintf('fit and minimum discount: ok\n');

fprintf('ALL TESTS PASSED\n');
