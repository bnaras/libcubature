# This is a modified version of the cubature library

The original is the cubature library, version 1.0.4 of November 2020, by
Steven G. Johnson, <https://github.com/stevengj/cubature>.

It was modified by Balasubramanian Narasimhan for the R package `cubature`
between December 2016 and December 2026. The original author is not responsible
for these changes. Please report problems with this version at
<https://github.com/bnaras/cubature/issues>, not to the original author.

Like the original, this version is distributed under the GNU General Public
License, version 2 or later. See the file `COPYING.md`. All notices in the
original files have been kept.

## Changes that affect results

| Date | Files | Change |
|---|---|---|
| December 2016 | `clencurt.h` | Generated with `M = 16`. The original has `M = 19`. This limits the highest order of `pcubature`. |
| April 2026 | `hcubature.c`, `pcubature.c`, `cubature.h` | New return code `CUBATURE_NOT_CONVERGED` (2) when `maxEval` is reached before the requested tolerance. The original returns 0. |
| April 2026 | `hcubature.c`, `pcubature.c`, `cubature.h` | New functions `hcubature_robust`, `hcubature_v_robust`, `pcubature_robust` and `pcubature_v_robust`. |
| December 2026 | `hcubature.c`, `pcubature.c`, `cubature.h` | The integration stops and returns `CUBATURE_FAILURE` (1) when the integral or its error is NaN or infinite. The original can return 0. |
| December 2026 | `hcubature.c` | The total error is summed again when its accumulated rounding error is not negligible, and before the integration stops. The original only adds and subtracts. With the increased errors of `hcubature_robust`, it could then miss that it had converged, or stop too early. No difference was seen without `robust`. |
| December 2026 | `hcubature.c`, `cubature.h` | New functions `hcubature_cut` and `hcubature_v_cut`, which cut the chosen dimensions at their center before the first evaluation. |
| December 2026 | `hcubature.c` | A lower limit above the upper limit is replaced by the limits in increasing order and a change of sign. The original is documented only for lower limits that are not above the upper ones. There, the error estimate of such an integral in one dimension is negative, so that the integration stops too early. |
| December 2026 | `converged.h` | `ERROR_PAIRED` uses the absolute values of a pair for the relative tolerance. In the original, a pair of negative values never meets it. |
| December 2026 | `pcubature.c` | A point that is beyond a limit because of rounding errors is moved to the limit. In the original, the integrand is evaluated there, for example at 1.2000000000000002 for the limits 1 and 1.2. |
| December 2026 | `pcubature.c` | More than 20 dimensions return `CUBATURE_FAILURE`. The original first writes past the end of an array, and checks the dimensions later. The code is the same if a starting order is above that of the largest rule. |
| December 2026 | `hcubature.c`, `pcubature.c` | The integration stops and returns `CUBATURE_FAILURE` if it would have to store more than 2^32 - 1 coordinates and values (`hcubature`) or values (`pcubature`), 34 GB. With one component, this is from 27 dimensions on in `hcubature`. In the original, their number overflows there, and values are written past the end. |
| December 2026 | `hcubature.c`, `pcubature.c` | If the integration fails before there are results, the value is 0 and the error infinite, not only if there is no rule for the number of dimensions. |
| December 2026 | `clencurt.h`, `clencurt_gen.c` | The weights of the rules `m = 15` and `m = 16`, with 65537 and 131073 points in each dimension, were wrong and are replaced. The generator computed `4*j*j` as an `int`, which overflows from `j = 23171` on. It now uses `long double`. The new weights are the doubles nearest to the true ones, computed with proven error bounds and not with the generator. In the original, the weights from `m = 15` to `m = 19` are wrong for this reason. |
| December 2026 | `pcubature.c` | The points of the first grid count for `maxEval`. The original leaves them out, so it can go on once more although `maxEval` is reached. |
| December 2026 | `hcubature.c`, `pcubature.c`, `converged.h`, `abserrors.h` (new), `cubature.h` | `hcubature_cut` and `hcubature_v_cut` have the new argument `size`, and there are the new functions `pcubature_size` and `pcubature_v_size` with this argument. With it, `reqAbsError` is not used for tiny integrands, where it could accept a wrong result. See `cubature.h`. The functions of the original do not change. |
| December 2026 | `hcubature.c`, `cubature.h` | `hcubature_cut` and `hcubature_v_cut` take the number of equal parts of each dimension, `parts`, in place of `cut`. The integration starts with a grid of regions. The functions of the original do not change. |

## Other changes

| Date | Files | Change |
|---|---|---|
| December 2016 to December 2026 | `Makefile` | Was replaced by one that builds only `libcubature.a`. Since December 2026, it is the original again, with the new file `abserrors.h`. The R package does not use it. |
| April 2025 and April 2026 | `hcubature.c` | If `_R_INTERFACE` is defined, an internal error calls `Rf_error` and does not end the process. |
| December 2026 | `hcubature.c`, `pcubature.c` | All memory is freed if the integrand returns a value other than 0, or if there is not enough memory. In the original, `hcubature` keeps the memory of all regions then. `pcubature` checks one more request for memory, where the original writes to address 0. |
| December 2026 | `hcubature.c`, `pcubature.c`, `cubature.h` | The comments on the functions with `robust` in their names, which were added in April 2026, no longer promise too much. No comment of the original was changed. |

`README.md`, `NEWS.md` and the directory `doc` are those of version 1.0.4.

The R package also contains a copy of `cubature.h` in `inst/include`.

The complete history is at <https://github.com/bnaras/libcubature>, in the
branch `R_pkg`. The branch `master` contains the original files.
