# Verification of the moving-trap estimates

The proof in the paper is analytic. These reproducible checks cover finite examples and algebraic formulas. They do not formalize the infinite-volume argument or the asymptotic estimates.

Run `python checks.py` with the Python 3 standard library. The supplied `results.json` was obtained with Python 3.12.14. The script uses assertions, so leave optimization disabled.

## One-particle coupling

On two sites with three available labels of each species, the script enumerates configurations differing by one label. It checks preservation of a single discrepancy and the required inclusion for every possible one-label jump and, in the finite-rate model, every pair-clock ring. Immediate cancellation always removes the highest-priority resident. There are 2,664 updates with immediate reaction and 43,740 with finite clocks.

## Last hits and stopping

A four-site cycle with lazy steps gives a finite analogue of Section 3. For every sequence of four target positions starting at zero, the script uses both certain hits and independent tests with unequal probabilities, at three pairs of walk speeds. For each remaining time interval it compares a backward hitting recursion, forward evolution with removal of detected mass, and summation over the last hit. It also checks conservation of total detection mass.

A second recursion optimizes the product of the two rewards over all joint stop, continue and mixed choices. At each time and pair of sites the optimum equals the product of the single-walk values. The reward is one plus three halves of the detection probability. The script finds a strict gain from stopping in 254 of the 384 cases. All last-hit and stopping checks use exact rational arithmetic.

## Cost of changing the Poisson intensities

For 19,461 rational inputs with square intensity ratio, the script compares the two branches of the optimized cost in Section 8 to its quadratic upper bound and the moving-trap cost. Six examples also compare numerical integrals of the optimized formula and the original entropy plus encounter cost at the optimizer. The two Simpson rules use 4,096 and 8,192 panels on each side of the change of branch and truncate at twelve Brownian standard deviations. The decimal integrals are numerical cross-checks without certified error bounds. The explicit bound in Theorem 1.1 follows from the analytic integral of the squared hitting probability.

## Typesetting

Run `xelatex -interaction=nonstopmode -halt-on-error paper.tex` twice in the manuscript directory. The PDF was built with TeX Live 2024, Times New Roman and TeX Gyre Termes Math.
