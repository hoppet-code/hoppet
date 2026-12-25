# Custom log(log(x)) and exp(exp(x))

HOPPET tabulates PDFs in `lnlnQ = log(log(Q/lambda))`. Each table lookup needs one such conversion, and setting up a table needs the inverse. With `-DHOPPET_USE_CUSTOM_MATHFUNCTIONS=ON` (default `OFF`) both use the functions in `src/custom_mathfunctions.f90` instead of the standard library.

## Method

The standard way needs two logarithms, the second waiting for the first. Here the result is computed in one step: the leading bits of `x` select one of many short intervals, and a polynomial of degree 7 around its centre gives the value. There is no division, and FMA instructions are not required.

| | `loglog(x)` | `expexp(x)` |
|---|---|---|
| Tabulated range | 4 to 2^30, 16 intervals per power of 2 | -0.5 to 3, 128 intervals per unit |
| Largest error | 7e-15 absolute, 2e-15 for x > 8 | 3e-15 relative |
| Table size | 28 kB | 32 kB |

- Outside these ranges the standard functions are used.
- The coefficients are computed when the first PDF table is allocated, which takes about 0.1 ms. They come from the Taylor series, reduced in degree with Chebyshev polynomials.
- Results differ from the standard library in the last digits.

Time per call on a Core Ultra 7 255H with gfortran 16, `-O3`:

| | Standard | Custom |
|---|---|---|
| `log(log(x))`, each call waiting for the previous one | 18.8 ns | 10.4 ns |
| `log(log(x))`, independent calls | 4.5 ns | 2.0 ns |
| `exp(exp(x))`, each call waiting for the previous one | 14.8 ns | 10.4 ns |
| `exp(exp(x))`, independent calls | 4.3 ns | 2.0 ns |

The tests `check-loglog-expexp` (accuracy) and `check-lnlnQ-lookup` (lookups near thresholds and at the ends of a table) run in `ctest` whether or not the option is on.

## References

An earlier version used the approximations of https://github.com/andriish/Approximations (branch `october`), which are ratios of polynomials fitted for the smallest maximum error. That repository started as the work of Matthias Jung and refers to:

- S. K. Khattri, *New close form approximations of ln(1 + x)*, The Teaching of Mathematics XII (2009) 1, 7-14, http://elib.mi.sanu.ac.rs/files/journals/tm/22/tm1212.pdf. The starting point: approximating logarithms by a ratio of two polynomials.
- https://apps.dtic.mil/dtic/tr/fulltext/u2/a080454.pdf. Curve fitting for the smallest maximum error as a linear program.
- lp_solve, http://lpsolve.sourceforge.net/5.5/. Used for the coefficients of orders 1 to 3.
- Ceres Solver, http://ceres-solver.org. Starting points for higher orders, refined with differential evolution.
- lmfit, https://jugit.fz-juelich.de/mlz/lmfit, and LAPACKE, https://www.netlib.org/lapack/lapacke.html. Mentioned for least-squares fits.
- `frexp`, https://en.cppreference.com/w/cpp/numeric/math/frexp. Splits a number into mantissa and exponent.
