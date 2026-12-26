# Verification of the moving-trap estimates

The proof in the paper is analytic. These reproducible checks cover finite examples, algebraic formulas and the interval certificates for the two trial costs. They do not formalize the infinite-volume argument or the asymptotic estimates.

From the directory containing `paper.tex`, run

```
python polar.py --verify
```

Python 3.12.14 with the standard library was used for the archived results. Leave assertions enabled. The command invokes the earlier checks, recomputes the examples, checks them against `results.json`, runs the independent interval certificate in `cost.py`, and compares its output with `cost.txt`. A successful run prints `All checks passed.`, 46,404 one-label updates, 58,586 rational checks and the integral certificate before running the new tests. To inspect the examples alone, run `python checks.py`.

## One-particle coupling

On two sites with three available labels of each species, the script enumerates configurations differing by one label. It checks preservation of a single discrepancy and the required inclusion for every possible one-label jump and, in the finite-rate model, every pair-clock ring. Immediate cancellation always removes the highest-priority resident. There are 2,664 updates with immediate reaction and 43,740 with finite clocks.

## Last hits and stopping

A four-site cycle with lazy steps gives a finite analogue of Section 3. For every sequence of four target positions starting at zero, the script uses both certain hits and independent tests with unequal probabilities, at three pairs of walk speeds. For each remaining time interval it compares a backward hitting recursion, forward evolution with removal of detected mass, and summation over the last hit. It also checks conservation of total detection mass.

A second recursion optimizes the product of the two rewards over all joint stop, continue and mixed choices. At each time and pair of sites the optimum equals the product of the single-walk values. The reward is one plus three halves of the detection probability. The script finds a strict gain from stopping in 254 of the 384 cases. All last-hit and stopping checks use exact rational arithmetic.

## Cost of changing the Poisson intensities

For 19,461 rational inputs with square intensity ratio, the script compares the two branches of the optimized cost in Section 8 to its quadratic upper bound and the moving-trap cost. Six examples also compare numerical integrals of the optimized formula and the original entropy plus encounter cost at the optimizer. The two Simpson rules use 4,096 and 8,192 panels on each side of the change of branch and truncate at twelve Brownian standard deviations. The decimal integrals are numerical cross-checks without certified error bounds. The elementary bound in the paper follows from the analytic integral of the squared hitting probability.

For twice as many blue particles as red in expectation, `cost.py` bounds the ratio of the optimized integral to the moving-trap cost by outward-rounded integer arithmetic. It uses 65,536 trapezoids, a bound on the Lipschitz constant of the derivative and a separate tail bound. The ratio lies strictly between 0.3770615 and 0.3770618. The upper endpoint bounds the normalized limsup of the survival cost. The lower endpoint applies only to the trial integral.

## Small imbalance and the limiting flow

The 4,821 additional rational checks in version 2 cover the following calculations.

* For the Poisson law the quadratic entropy cost is minimized over both intensity changes with prescribed difference. For the sign law the corresponding expression is the reciprocal variance times the squared charge change. There are 3,234 parameter choices for these paired identities.
* In 1,575 examples the product rule for the weighted current equation in Section 9 is checked on the values and derivatives of the weight, the flux and the current.
* For the equal-speed formula, take a lazy walk with probabilities 1/4, 1/2, 1/4 and mesh equal to the square root of 2/n. Its n-step kernel has squared norm `binom(4n,2n)/16^n`. Five cases compare the binomial identity with direct summation. In seven cases up to n = 4096 the square of the discrete minimum, given by `1/(2*n*norm2**2)` with `norm2` the squared norm, lies strictly between pi and `pi*(1+1/(4n))`. The tests enclose pi by rational alternating sums in Machin's formula. The displayed coefficients use decimal rounding.

## Fixed bias and the charge action

The additional file `fixed.py` runs the following exact checks and compares the output with `fixed.txt`.

* In each of 46,656 six-jump histories on two sites an A is set aside after the first jump. The sum of the B lifetime extensions is at most the remaining time, and the number of extended labels at any one step is at most one. The script finds 4,140 histories with more than one extended lifetime in total. It removes all later B visitors to one site from the initial state and verifies absence of any later B visitor in the modified background, including the moment of death.
* The binomial factors in the Poisson insertion and removal calculation are checked on 570 choices of counts and intensities.
* The common diffusivity of the sum and difference, the weighted bound on the difference drift, and the cell energy bound are tested on 13,552 choices of slopes, charges and drift.

The infinite-volume construction, the limiting trajectory, the path large deviation principle and the survival exponent are proved analytically in the manuscript.

## Reflection and the two-stage bound

Version 4 adds two independent checks.

* `polar.py` checks the dual inequalities of Proposition 16.2 using rational exponentials. It covers both endpoint values of the affine comparison for 8,000 interior cases, the initial comparison with the binary entropy envelope for 468 choices, 252 kernel comparisons and 55 orientation entropy tests. The exact counts are in `polar.txt`.
* `trial.py` bounds the ratio of the two-stage trial cost in Corollary 18.3 to the trap prediction at common speed and a two-to-one Poisson intensity ratio. The calculation uses a Taylor majorant for the entropy, Gaussian integrals, 65,536 rectangles with monotone factors, an analytic first-cell estimate and a Gaussian tail bound. Outward-rounded integer and rational arithmetic gives the bounds in `trial.txt`. The upper bound on the true ratio is 0.358141. For unequal jump rates the earlier 0.3770618 bound on the limit superior remains applicable.

Running `python polar.py --verify` launches all the earlier checks and compares both new outputs with their text files. A successful run ends with `All checks through version 4 passed.` The tests supplement the proofs. Passing finitely many algebraic examples does not certify the limiting arguments.

## Typesetting

Run `xelatex -interaction=nonstopmode -halt-on-error paper.tex` three times in the manuscript directory. The PDF was built with TeX Live 2024, Times New Roman and TeX Gyre Termes Math.
