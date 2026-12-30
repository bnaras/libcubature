/* This file was added by Balasubramanian Narasimhan in December 2026 for the R
 * package cubature. It is distributed under the same license as the other
 * files, see COPYING.md. */

/* The absolute tolerance of each integrand, if it follows their size, see
   hcubature_cut in cubature.h. This is shared between hcubature.c and
   pcubature.c.

   size[j] is at least the integral of the absolute value of integrand j, as
   far as it is known, and l1[j] is an estimate of this integral. An absolute
   tolerance above the relative one times the size accepts larger errors than
   the relative one allows. Then the relative one times l1 takes its place. It
   is not applied to the integral itself, because this can be 0. A relative
   tolerance below reqAbsError, which stands for the rounding errors of an
   integrand of size 1, cannot be reached, so level is not below it.
   Without size, all have the tolerance reqAbsError, and absErrors is NULL.
   l1 and absErrors can be the same array. */
static void set_abs_errors(unsigned fdim, double reqAbsError, double reqRelError,
			   const double *size, const double *l1,
			   double *absErrors)
{
     double level = reqRelError > reqAbsError ? reqRelError : reqAbsError;
     unsigned j;
     for (j = 0; size && j < fdim; ++j) {
	  double small = level * l1[j];
	  absErrors[j] = level * size[j] < reqAbsError && small < reqAbsError
	       ? small : reqAbsError;
     }
}
