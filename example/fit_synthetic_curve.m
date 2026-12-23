% Demonstration on SYNTHETIC data written for this repo. No market data.
%
% 1. Pick a known zero curve.
% 2. Price made-up bonds from it.
% 3. Fit the spline discount curve to those prices by least squares.
% 4. Compare the fitted zero rates with the known ones.
%
% Run from the repo root:  octave-cli example/fit_synthetic_curve.m

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'src'));

% --- 1. Known zero curve: continuously compounded, starts at 2%, tends to 4.5%
true_zero = @(t) 0.045 - 0.025 * exp(-t / 4);
true_D    = @(t) exp(-true_zero(t) .* t);

% --- 2. 30 bonds, maturities 1 to 30 years, annual coupons, face value 100
maturity = (1:30)';
coupon   = 2 + mod(maturity, 4);       % 2, 3, 4 or 5 per year
n = numel(maturity);

k = max(3, round(sqrt(n)));            % McCulloch's rule: 5 here. Try 8 or 12.
knots = mc_knots(maturity, k);

% --- 3. Fit the discount curve to the prices
times = cell(n, 1);
cash = cell(n, 1);
price = zeros(n, 1);
for i = 1:n
    times{i} = (1:maturity(i))';
    cash{i} = coupon(i) * ones(maturity(i), 1);
    cash{i}(end) = cash{i}(end) + 100;
    price(i) = cash{i}' * true_D(times{i});
end
fit = mc_fit(times, cash, price, knots);

% --- 4. Compare zero rates, from 1 year (shortest bond) to 30 years
t = linspace(1, 30, 291)';
[~, zero_fit] = mc_eval(fit, t);
error_bp = 1e4 * (zero_fit - true_zero(t));
[max_bp, at] = max(abs(error_bp));

fprintf('bonds: %d, coefficients: %d\n', n, k);
fprintf('knots (years):%s\n', sprintf(' %.2f', knots));
fprintf('price RMSE: %.4f per 100 face\n', fit.RMSE);
fprintf('zero rate error, 1 to 30 years: RMSE %.2f bp, max %.2f bp at %.1f years\n', ...
    sqrt(mean(error_bp.^2)), max_bp, t(at));

fig = figure('visible', 'off', 'color', 'w');
h1 = plot(t, 100*true_zero(t), '-', 'color', [150 195 245]/255, 'linewidth', 6);
hold on
h2 = plot(t, 100*zero_fit, '-', 'color', [200 70 10]/255, 'linewidth', 2);
grid on
set(gca, 'gridcolor', [0.8 0.8 0.8], 'gridalpha', 1);
xlim([0 30]);
xlabel('Maturity (years)');
ylabel('Zero rate (%, continuous)');
title('True and fitted zero rates, synthetic bonds');
legend([h1 h2], {'True curve', 'Fitted spline'}, 'location', 'southeast');
print(fig, fullfile(here, 'fitted_curve_plot.png'), '-dpng', '-r150');
