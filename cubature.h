/* This file was modified by Balasubramanian Narasimhan in April 2026 and December
 * 2026 for the R package cubature. The changes are listed in
 * src/libcubature/MODIFICATIONS.md in the source of that package. The original
 * notice follows. */

/* Adaptive multidimensional integration of a vector of integrands.
 *
 * Copyright (c) 2005-2013 Steven G. Johnson
 *
 * Portions (see comments) based on HIntLib (also distributed under
 * the GNU GPL, v2 or later), copyright (c) 2002-2005 Rudolf Schuerer.
 *     (http://www.cosy.sbg.ac.at/~rschuer/hintlib/)
 *
 * Portions (see comments) based on GNU GSL (also distributed under
 * the GNU GPL, v2 or later), copyright (c) 1996-2000 Brian Gough.
 *     (http://www.gnu.org/software/gsl/)
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; either version 2 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program; if not, write to the Free Software
 * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
 *
 */

#ifndef CUBATURE_H
#define CUBATURE_H

#include <stdlib.h> /* for size_t */

#ifdef __cplusplus
extern "C"
{
#endif /* __cplusplus */

/* USAGE: Call hcubature or pcubature with your function as described
          in the README file. */

/* a vector integrand - evaluates the function at the given point x
   (an array of length ndim) and returns the result in fval (an array
   of length fdim).   The void* parameter is there in case you have
   to pass any additional data through to your function (it corresponds
   to the fdata parameter you pass to cubature).  Return 0 on
   success or nonzero to terminate the integration. */
typedef int (*integrand) (unsigned ndim, const double *x, void *,
                          unsigned fdim, double *fval);

/* a vector integrand of a vector of npt points: x[i*ndim + j] is the
   j-th coordinate of the i-th point, and the k-th function evaluation
   for the i-th point is returned in fval[i*fdim + k].  Return 0 on success
   or nonzero to terminate the integration. */
typedef int (*integrand_v) (unsigned ndim, size_t npt,
			    const double *x, void *,
			    unsigned fdim, double *fval);

/* Different ways of measuring the absolute and relative error when
   we have multiple integrands, given a vector e of error estimates
   in the individual components of a vector v of integrands.  These
   are all equivalent when there is only a single integrand. */
typedef enum {
     ERROR_INDIVIDUAL = 0, /* individual relerr criteria in each component */
     ERROR_PAIRED, /* paired L2 norms of errors in each component,
		      mainly for integrating vectors of complex numbers */
     ERROR_L2, /* abserr is L_2 norm |e|, and relerr is |e|/|v| */
     ERROR_L1, /* abserr is L_1 norm |e|, and relerr is |e|/|v| */
     ERROR_LINF /* abserr is L_\infty norm |e|, and relerr is |e|/|v| */
} error_norm;

/* Integrate the function f from xmin[dim] to xmax[dim], with at most
   maxEval function evaluations (0 for no limit), until the given
   absolute or relative error is achieved.  val returns the integral,
   and err returns the estimate for the absolute error in val; both
   of these are arrays of length fdim, the dimension of the vector
   integrand f(x). The return value of the function is one of:

     CUBATURE_SUCCESS         (0) - converged to the requested tolerance
     CUBATURE_FAILURE         (1) - internal error (e.g. allocation failure,
                                    invalid parameters); val/err are unset.
                                    Also if the integral or its error is NaN
                                    or infinite; val/err then hold these
                                    values
     CUBATURE_NOT_CONVERGED   (2) - the maxEval budget was exhausted before
                                    the requested tolerance was reached;
                                    val/err hold the best available estimate
                                    and its (possibly large) error bound,
                                    which the caller should treat as
                                    best-effort, not guaranteed

   Note: prior versions returned CUBATURE_SUCCESS even when maxEval was
   exhausted without meeting the tolerance. Callers that relied on that
   silent behavior should now explicitly check for CUBATURE_NOT_CONVERGED
   and act accordingly. */
#define CUBATURE_SUCCESS        0
#define CUBATURE_FAILURE        1
#define CUBATURE_NOT_CONVERGED  2

/* adapative integration by partitioning the integration domain ("h-adaptive")
   and using the same fixed-degree quadrature in each subdomain, recursively,
   until convergence is achieved. */
int hcubature(unsigned fdim, integrand f, void *fdata,
	      unsigned dim, const double *xmin, const double *xmax,
	      size_t maxEval, double reqAbsError, double reqRelError,
	      error_norm norm,
	      double *val, double *err);

/* as hcubature, but vectorized integrand */
int hcubature_v(unsigned fdim, integrand_v f, void *fdata,
		unsigned dim, const double *xmin, const double *xmax,
		size_t maxEval, double reqAbsError, double reqRelError,
		error_norm norm,
		double *val, double *err);

/* as hcubature / hcubature_v, but with optional "robust" error
   estimation enabled. When robust != 0, three additional safeguards
   are active, at the cost of some extra flops per region and more
   function evaluations:
   (1) in two or more dimensions, a degree-3 null rule difference is
       computed alongside the existing degree-5 one and combined with a
       Cuhre-style decay-check formula (Berntsen, Espelid & Genz, ACM
       TOMS 17(4), 437-451 (1991));
   (2) a parent-child consistency check is applied at the split step,
       inflating the children's error by the discrepancy between the
       sum of their estimates and the parent's prior estimate;
   (3) a suspect-region detector based on running peak density flags
       large regions whose density is far below the observed peak and
       forces further subdivision.
   When robust == 0 the behavior is identical to hcubature /
   hcubature_v, bit-for-bit, and no extra work is done.
   These safeguards address the TODO at the top of hcubature.c (two-
   level error estimation). A wrong result that is reported as
   converged becomes less frequent in one dimension, and only slightly
   less frequent in two and three dimensions. The evaluation points of
   the rule are the same, so nothing changes if all points of the first
   evaluation miss the important part of the integrand. */
int hcubature_robust(unsigned fdim, integrand f, void *fdata,
		     unsigned dim, const double *xmin, const double *xmax,
		     size_t maxEval, double reqAbsError, double reqRelError,
		     error_norm norm,
		     double *val, double *err, int robust);
int hcubature_v_robust(unsigned fdim, integrand_v f, void *fdata,
		       unsigned dim, const double *xmin, const double *xmax,
		       size_t maxEval, double reqAbsError, double reqRelError,
		       error_norm norm,
		       double *val, double *err, int robust);

/* as hcubature_robust / hcubature_v_robust, but every dimension i is cut
   into parts[i] equal parts before the first evaluation. The integration
   then starts with parts[0] * parts[1] * ... regions, and evaluates all of
   them, even if this is more than maxEval. A number below 2 means no cut,
   and parts can be NULL. Use this if the integrand has narrow peaks, which
   the points of a single region can miss, or if it is discontinuous at
   one of the cuts. The error estimate may not notice a discontinuity
   inside a region. If there are too many regions, CUBATURE_FAILURE is
   returned before the integrand is evaluated.

   If size is not NULL, reqAbsError stands for the rounding errors of an
   integrand of size 1, and the absolute tolerance follows smaller sizes.
   size is an array of length fdim. size[j] has to be the largest absolute
   value of integrand j so far, times the volume of the range. f has to
   update it at every call, starting from 0. Where reqAbsError is larger
   than reqRelError times size[j], it could accept a wrong result. There,
   the absolute tolerance is reqRelError times an estimate of the integral
   of the absolute value of integrand j. It is never above reqAbsError. */
int hcubature_cut(unsigned fdim, integrand f, void *fdata,
		  unsigned dim, const double *xmin, const double *xmax,
		  size_t maxEval, double reqAbsError, double reqRelError,
		  error_norm norm,
		  double *val, double *err, int robust, const int *parts,
		  const double *size);
int hcubature_v_cut(unsigned fdim, integrand_v f, void *fdata,
		    unsigned dim, const double *xmin, const double *xmax,
		    size_t maxEval, double reqAbsError, double reqRelError,
		    error_norm norm,
		    double *val, double *err, int robust, const int *parts,
		    const double *size);

/* adaptive integration by increasing the degree of (tensor-product
   Clenshaw-Curtis) quadrature rules ("p-adaptive"), rather than
   subdividing the domain ("h-adaptive").  Possibly better for
   smooth integrands in low dimensions. */
int pcubature_v_buf(unsigned fdim, integrand_v f, void *fdata,
		    unsigned dim, const double *xmin, const double *xmax,
		    size_t maxEval, 
		    double reqAbsError, double reqRelError,
		    error_norm norm,
		    unsigned *m,
		    double **buf, size_t *nbuf, size_t max_nbuf,
		    double *val, double *err);
int pcubature_v(unsigned fdim, integrand_v f, void *fdata,
		unsigned dim, const double *xmin, const double *xmax, 
		size_t maxEval, double reqAbsError, double reqRelError, 
		error_norm norm,
		double *val, double *err);
int pcubature(unsigned fdim, integrand f, void *fdata,
	      unsigned dim, const double *xmin, const double *xmax,
	      size_t maxEval, double reqAbsError, double reqRelError,
	      error_norm norm,
	      double *val, double *err);

/* Robust variants of pcubature / pcubature_v: when robust > 0, the
   Clenshaw-Curtis rule starts at order m=robust in every dimension
   (instead of m=0), providing denser initial sampling that is less
   likely to miss a narrow part of the integrand. It starts with
   (2^(robust+1)+1)^dim function evaluations. robust = 0 is identical
   to the non-robust entry points. A narrow peak can still be missed;
   if its position is known, integrate over a small region around it. */
int pcubature_robust(unsigned fdim, integrand f, void *fdata,
		     unsigned dim, const double *xmin, const double *xmax,
		     size_t maxEval, double reqAbsError, double reqRelError,
		     error_norm norm,
		     double *val, double *err, int robust);
int pcubature_v_robust(unsigned fdim, integrand_v f, void *fdata,
		       unsigned dim, const double *xmin, const double *xmax,
		       size_t maxEval, double reqAbsError, double reqRelError,
		       error_norm norm,
		       double *val, double *err, int robust);

/* as pcubature_robust / pcubature_v_robust, with an absolute tolerance
   that follows the size of the integrands, see hcubature_cut. */
int pcubature_size(unsigned fdim, integrand f, void *fdata,
		   unsigned dim, const double *xmin, const double *xmax,
		   size_t maxEval, double reqAbsError, double reqRelError,
		   error_norm norm,
		   double *val, double *err, int robust, const double *size);
int pcubature_v_size(unsigned fdim, integrand_v f, void *fdata,
		     unsigned dim, const double *xmin, const double *xmax,
		     size_t maxEval, double reqAbsError, double reqRelError,
		     error_norm norm,
		     double *val, double *err, int robust, const double *size);

#ifdef __cplusplus
}  /* extern "C" */
#endif /* __cplusplus */

#endif /* CUBATURE_H */
