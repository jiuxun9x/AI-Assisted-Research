# Computational certificate for the bidisc Bohr radius

The proof uses a rational upper witness for the radius, a box enclosure for the
active coordinates, and a bound on the continuous endpoint expression in
Proposition 5.1. Appendix B gives the witness and quadratic inequality,
Appendix C gives the coordinate enclosure, and Appendix D gives the
interpolation, tails, and roundoff bounds for the endpoint estimate.

| Stage | Program | Evidence |
| --- | --- | --- |
| Rational witness and active-coordinate bisection | geometry.py | geometry-replay.json. The witness uses t = 3559/10000 and total degrees through 15. The bisection accepts 925 rectangles and excludes 9. |
| Curvature and phase-grid constants | check-constants.js | constants-replay.json. The curvature upper bound is 24.510849167689, so the interval estimate may use 26. |
| Finite endpoint evaluations | run-grid.py, rankstar-scope-fast.js, its two JS input templates, and haar-kernel.cc | rankstar-scope.json and rankstar-scope-*.log contain the parameter bands and all 47 endpoint records. |
| Balanced baseline and continuous intervals | rankstar-baseline-loss.js and verify-rankstar-base.js | interval-certificate.json gives the 11 bands and all 36 interval upper bounds on the scale 10^12. |
| Full execution | replay.sh full | replay-full.txt is the recorded run with CXX=clang++. Each recomputed record matches the supplied record. |

The largest interval bound is 998384994616 / 10^12 < 1. The endpoint
calculation uses IEEE binary64 for the truncated grid evaluation with the
explicit allowance in Appendix D. The coefficient recurrences, geometry,
roundoff allowances, and interpolation comparisons use integer or rational
bounds as specified in the manuscript.

Run **bash replay.sh logs** from the certificate directory to recompute
the rational checks and verify the interval bounds using the stored records.
Run **CXX=clang++ bash replay.sh full** there to recompute the endpoint records
before checking the intervals. The binary grid input is little-endian and the
C++ reader consumes native IEEE binary64 doubles, so a full replay requires a
little-endian system. The input templates are read by
rankstar-scope-fast.js, which sets the constants for the final parameter bands.

## Phase interpolation and the balanced correction

The phase interpolation remainder uses the Euclidean norm of `(1, m)` for
physical atoms, where the Bloch vector `m` has norm at most one. For a
given monomial, let `E_0, E_1, E_2, E_3` be its four vectors in the
atom's Pauli coordinates, corresponding to the state factors
`1, x, y, z_0`. The state dependence can be written as
`E_0 + E_1 + (x - 1) E_1 + u (-s E_2 + c E_3) + b (c E_2 + s E_3)`.
For each of the four summands, Cauchy–Schwarz bounds its pairing with
`(1, m)` by `sqrt(2)` times its Euclidean norm. The multipliers for
`1 - x, |u|, |b|` are the corresponding bounds in the band
configuration, checked by `check-constants.js`. The central
postprocessor adds three fixed-point units to the absolute value of
each real and imaginary coordinate before squaring. The original
floors in the kernels contribute at most two units when summing, or at
most `|c| + |s|` units in the rotated components, where the rotation
itself contributes at most one additional unit. Upward integer square
roots and divisions bound the resulting sum with weights
`7a^2 + 10ab + 7b^2`. The scaling in the central postprocessor and the
band driver gives the factor `(1/10) * (22/7)^2 / (12 P^2)`.

The exact scaled vertices bound the maxima at phase nodes. Exchanging
the two phases permutes the exact pairs of phase nodes and the signed
atom vertices. The replay uses one computed maximum for both opposite
phase bins, with a uniform error bound relative to their common exact
maximum. It adds the physical-atom remainder to the average of those
node bounds.

The band driver records totals before including the balanced family.
For a bound `V` on `10^12 B_r(t)` at the fixed radius, the recurrence
in `rankstar-baseline-loss.js` rounds the coefficient moduli upward
through total degree 30. It bounds the remaining terms by the sum of
`2 d r^d` over degrees `d >= 31`. The final endpoint total is the
driver total plus `ceil(7 (V - 10^12) / 100)`. The corrected totals
are the inputs to the interval verifier.

## Binary64 error budget

Let `R` be a stored kernel and `F` and `H` the first and second convolution
tables in `haar-kernel.cc`. The two recurrences add a predecessor
multiplied by a stored phase. With `q = 1 + 3e-12`, each phase has modulus
at most `q`. In each update the real components use two multiplications and
two additions or subtractions. A bound of 5000 for their intermediate
magnitudes gives a complex local error of less than `e = 4e-12`. This
magnitude bound follows inductively from `|R| < 11` and the recurrence
bounds `|F| < 122` and `|H| < 400`. In the second pass, a coefficient
of total degree at most ten has at most `(j+1)(k+1) <= 36` contributing
terms, giving the bound `(11 + e) * 36 * q^10 + e * S < 400`, with
`S = 1 + q + ... + q^10`.

Relative to the exact recurrence on the stored inputs, the errors in
`F` and `H` are bounded by `e * S` and `e * S * (S + 1)`.
The second bound is less than `6e-10`. The change in the expanded
convolution from perturbing the input kernels and phases is at most
`121 * (3e-12 + 11 * 3e-11)`, so the combined error is less than
`5e-8`. It is doubled in `2H - R`. The absolute Pauli weights for
that contribution sum to less than 0.8, since the two factors have
coordinate sums bounded by `1 + sqrt(3)` and
`1 + (21/20) * sqrt(3)` before rounding, and the code multiplies by
0.1. Both Pauli coordinate sums are below 3, and each changes by less
than `6e-12` in the sum of absolute coordinate errors. The sum of
the changes of their pairwise products is below `4e-11`. Since each
entry of `2H - R` has modulus below 811, these coordinate errors
contribute less than `4e-9` after multiplication by 0.1.
The rounded unperturbed coefficients, formed from four kernels of
modulus below 4, contribute less than `4e-11`. The arithmetic in the
Pauli synthesis stays below `1e-10` per complex coefficient. Together
these estimates give a total coefficient error below `3e-7` and a
modulus below 1000 for each synthesized coefficient.

Each coefficient's modulus is 1-Lipschitz and the sum of the 63 stored
weights is below 0.5. Coefficient perturbations thus affect each score by
less than `1.5e-7`. The weight error is below `2e-12` per term, giving
a contribution below `2e-7`.

Write `u0 = 2^-53` for unit roundoff and `a0 = 2^-1075` for half the
smallest positive subnormal. For round-to-nearest IEEE binary64 the
absolute error of an individual operation on an exact result `z` is
at most `u0 |z| + a0` in the absence of overflow. If `m^2 = x^2 + y^2`,
the rounded sum `W` of the two rounded squares satisfies
`|W - m^2| <= (2 u0 + u0^2) m^2 + (3 + 2 u0) a0`.
Consequently `|sqrt(W) - m| <= 3 u0 m + 2 sqrt(a0)`. For
`W >= m^2` this follows by separating the relative and absolute
parts of the upper bound. For `W < m^2` and `m >= 2 sqrt(a0)`, divide
the squared-modulus error by `m + sqrt(W)`. When `W < m^2` and
`m < 2 sqrt(a0)`, the difference is at most `m`. Rounding the root
adds at most `1001 u0 + a0` for `m < 1000`, so the modulus error is
below `1e-12`, including gradual underflow. The rounded addition of
`1e-8` in the kernel gives a value at least as large as the rounded
modulus.
The at most 126 weighted products and additions use values bounded
by 1000, contributing less than `2e-11` in total.

The scalar inputs to the penalties have explicit bounds. In the JS
driver, `c` and `s` come from divisions of integers below `2e6`,
which are represented exactly. The normalized grid coordinates
`u` and `b` also come from a single division of exact integers.
Each division incurs at most `u0` of absolute error. The same error
bound applies to each of the decimal penalty constants. Computing
`c2 = c*c - s*s` and `s2 = 2*c*s` thus introduces errors of at most
`7 u0` and `6 u0`, respectively. The state coordinates `y` and
`z_0` are formed by two products and an addition on grid integers
of magnitude at most 570, followed by division by 1000. Their error
is below `5 u0`. The error in `x` is below `2e-12` by the
integer square-root construction.

Each generated atom coordinate has magnitude below 1.06 and error
below `2e-12`. Forming either rotated state coordinate
`c2*y + s2*z_0` or `c2*z_0 - s2*y` adds at most `40 u0` of
total error relative to the exact rotation. Thus each of the three
dot-product terms in the linear penalty has error below `5e-12`,
including its product rounding. Their rounded sum with 1 differs
from the exact sum by less than `2e-11`. Multiplication by 0.0285
gives absolute error below `1e-12`. In the quadratic terms, the
factors `c,s,u,b` and the constants have magnitude at most one.
Telescoping the products bounds the first term's error by `9 u0`.
In the second term the sum `b*b + u*u` is below 1 and has error below
`7 u0`. The remaining factors and products give a total error below
`16 u0`. Adding the two terms costs at most `2 u0`. Including
the rounding of the constant term, the two subtractions, and the
addition to the score still gives scalar penalty error below
`1e-10`. The scalar errors together are below `1e-8`.

Taking a maximum and averaging each preserve a uniform absolute error
bound. Multiplication of a node score by `10^12` has roundoff smaller
than one integer unit. The kernel applies the ceiling and adds three
units, then uses exact unsigned integers for the sum and the upward
average. The worst-case sum for at most 256 phases fits in 64 bits. The
`1e-5` allowance covers the errors above before the interval comparison.
