# Yield curve splines

MATLAB code that fits a discount curve to bond prices with the cubic splines in McCulloch (1975).

![True and fitted zero rates on synthetic bonds](example/fitted_curve.svg)

*Made-up bonds priced from a known curve. The default fit is within 8.53 basis points (RMSE) of the true zero rates from 1 to 30 years, with the largest error, 51 basis points, at 1 year.*

## How it works

1. `mc_knots.m` places the knots so that each gap holds about the same number of bonds.
2. `mc_basis.m` builds the spline basis from the paper's piecewise definition.
3. `mc_fit.m` finds the curve that best matches the bond prices by least squares.
4. `mc_eval.m` turns the fit into discount factors, zero rates and forward rates.

`mc_min_discount.m` checks that no fitted discount factor is zero or negative.

## Run it

    octave-cli tests/run_tests.m
    octave-cli example/fit_synthetic_curve.m

Tested in GNU Octave 8.4.

## Credits

From a graduate team project by Peter Ngaba, Dongwei Zhang and Reina Cadena.

- **Peter Ngaba:** the basis and knot functions, from his own pseudocode of the paper.
- **Dongwei Zhang:** the fit, evaluation and minimum-discount functions.

The basis was later corrected, and the tests and example were added, with AI assistance. The team's market data is not included.

## Limits

This leaves out the paper's tax adjustment, and it does not force forward rates to stay positive.

McCulloch, J. H. (1975). The Tax-Adjusted Yield Curve. *Journal of Finance*, 30(3), 811-830.
