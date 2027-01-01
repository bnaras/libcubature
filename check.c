/* Small examples for the proposed changes to hcubature.c, pcubature.c and
   converged.h. Compile and run in the directory of the library:

   cc -o check check.c hcubature.c pcubature.c -lm && ./check
*/
#include <stdio.h>
#include <math.h>
#include <unistd.h>
#include <sys/resource.h>
#include <sys/wait.h>
#include "cubature.h"

typedef int (*routine)(unsigned, integrand, void *, unsigned, const double *,
		       const double *, size_t, double, double, error_norm,
		       double *, double *);

static size_t n; /* number of evaluations */

/* the normal density with mean 0 and standard deviation *data */
static int f_normal(unsigned d, const double *x, void *data, unsigned fd, double *v)
{
     double s = *(double *) data, z = x[0] / s;
     (void) d; (void) fd; ++n;
     v[0] = exp(-z * z / 2) / (s * sqrt(2 * acos(-1)));
     return 0;
}

/* 1 + cos(w x), with w = *data */
static int f_cos(unsigned d, const double *x, void *data, unsigned fd, double *v)
{ (void) d; (void) fd; ++n; v[0] = 1 + cos(*(double *) data * x[0]); return 0; }

/* x^0.1 */
static int f_root(unsigned d, const double *x, void *data, unsigned fd, double *v)
{ (void) d; (void) data; (void) fd; ++n; v[0] = pow(x[0], 0.1); return 0; }

/* NaN for x < 0.5 */
static int f_nan(unsigned d, const double *x, void *data, unsigned fd, double *v)
{ (void) d; (void) data; (void) fd; ++n; v[0] = sqrt(x[0] - 0.5); return 0; }

/* infinite at the center of the interval */
static int f_inf(unsigned d, const double *x, void *data, unsigned fd, double *v)
{ (void) d; (void) data; (void) fd; ++n; v[0] = 1 / sqrt(fabs(x[0] - 0.5)); return 0; }

static int f_kink(unsigned d, const double *x, void *data, unsigned fd, double *v)
{
     unsigned i;
     (void) data; (void) fd; ++n;
     v[0] = 1;
     for (i = 0; i < d; ++i) v[0] *= sqrt(fabs(x[i] - 0.3));
     return 0;
}

/* a complex number whose real and imaginary parts have the sign *data */
static int f_pair(unsigned d, const double *x, void *data, unsigned fd, double *v)
{
     double s = *(double *) data;
     (void) d; (void) fd; ++n;
     v[0] = s * exp(-x[0]);
     v[1] = s * sqrt(x[0]);
     return 0;
}

/* p (1+x)^(-1-p) on (0,Inf); the exact integral is 1 */
static double tail(double x, double p) { return p * pow(1 + x, -1 - p); }

/* x = t/(1-t), infinity at t = 1 */
static int f_one(unsigned d, const double *t, void *data, unsigned fd, double *v)
{
     double s = 1 - t[0];
     (void) d; (void) fd; ++n;
     v[0] = tail(t[0] / s, *(double *) data) / (s * s);
     return 0;
}

/* x = (1-t)/t, infinity at t = 0 */
static int f_zero(unsigned d, const double *t, void *data, unsigned fd, double *v)
{
     (void) d; (void) fd; ++n;
     v[0] = tail((1 - t[0]) / t[0], *(double *) data) / (t[0] * t[0]);
     return 0;
}

/* NaN beyond the upper limit *data */
static int f_edge(unsigned d, const double *x, void *data, unsigned fd, double *v)
{ (void) d; (void) fd; ++n; v[0] = sqrt(*(double *) data - x[0]); return 0; }

/* stops the integration after 1000 evaluations */
static int f_stop(unsigned d, const double *x, void *data, unsigned fd, double *v)
{ f_kink(d, x, data, fd, v); return n == 1000; }

static double megabytes(void) /* the most memory that was in use so far */
{
     struct rusage u;
     getrusage(RUSAGE_SELF, &u);
#ifdef __APPLE__
     return u.ru_maxrss / 1048576.;
#else
     return u.ru_maxrss / 1024.;
#endif
}

static void show(const char *what, routine r, integrand f, void *data,
		 unsigned dim, unsigned fdim, double from, double to,
		 double tol, double exact)
{
     double a[64], b[64], val[2] = {0, 0}, err[2] = {0, 0};
     unsigned i;
     int code;
     for (i = 0; i < 64; ++i) { a[i] = from; b[i] = to; }
     n = 0;
     code = r(fdim, f, data, dim, a, b, 1000000, 0, tol,
	      fdim == 2 ? ERROR_PAIRED : ERROR_INDIVIDUAL, val, err);
     printf("%-42s return %d  value %-10.6g error %-10.3g exact %-9.6g evaluations %lu\n",
	    what, code, val[0], err[0], exact, (unsigned long) n);
}

/* all components are 1 */
static int f_ones(unsigned d, const double *x, void *data, unsigned fd, double *v)
{ (void) d; (void) x; (void) data; while (fd-- > 0) v[fd] = 1; return 0; }

static void many(const char *what, routine r, unsigned dim, unsigned fdim)
{
     static double a[64], b[64], val[4096], err[4096];
     unsigned i;
     int status;
     pid_t child;
     fflush(stdout);
     child = fork();
     if (child == 0) {
	  for (i = 0; i < 64; ++i) { a[i] = 0; b[i] = 1; }
	  _exit(r(fdim, f_ones, 0, dim, a, b, 1, 0, 1e-3, ERROR_INDIVIDUAL, val, err));
     }
     waitpid(child, &status, 0);
     if (WIFEXITED(status)) printf("%-42s return %d\n", what, WEXITSTATUS(status));
     else printf("%-42s CRASH, signal %d\n", what, WTERMSIG(status));
}

int main(void)
{
     double k1 = (2. / 3) * (pow(0.3, 1.5) + pow(0.7, 1.5)); /* one factor of f_kink */
     double plus = 1, minus = -1, p;
     double sd[] = {1e-3, 1e-4, 5e-5, 2e-5, 1e-5};
     int i;

     printf("1. The weights of the rules with 65537 or more points, in pcubature\n");
     printf("normal density with standard deviation s on (-1,1)\n");
     for (i = 0; i < 5; ++i) {
	  char s[60];
	  sprintf(s, "s = %.0e", sd[i]);
	  show(s, pcubature, f_normal, &sd[i], 1, 1, -1, 1, 1e-8, 1);
     }
     p = 1e5;
     show("1 + cos(100000 x) on (-1,1)", pcubature, f_cos, &p, 1, 1, -1, 1, 1e-8, 2 + 2 * sin(p) / p);
     printf("x^0.1 on (0,1)\n");
     for (p = 1e-8; p > 5e-12; p /= 10) {
	  double a = 0, b = 1, val, err;
	  int code;
	  n = 0;
	  code = pcubature(1, f_root, 0, 1, &a, &b, 0, 0, p, ERROR_INDIVIDUAL, &val, &err);
	  printf("relative tolerance %-23.0e return %d  value %.12f  actual error %-8.1e estimated error %-8.1e evaluations %lu\n",
		 p, code, val, fabs(val - 1 / 1.1), err, (unsigned long) n);
     }

     printf("\n2. NaN and infinite results\n");
     show("hcubature, NaN for x < 0.5", hcubature, f_nan, 0, 1, 1, 0, 1, 1e-6, NAN);
     show("pcubature, NaN for x < 0.5", pcubature, f_nan, 0, 1, 1, 0, 1, 1e-6, NAN);
     show("hcubature, infinite at the center", hcubature, f_inf, 0, 1, 1, 0, 1, 1e-6, 2 * sqrt(2));
     show("pcubature, infinite at the center", pcubature, f_inf, 0, 1, 1, 0, 1, 1e-6, 2 * sqrt(2));

     printf("\n3. Lower limit above the upper limit\n");
     show("hcubature, 1 dimension, 0 to 1", hcubature, f_kink, 0, 1, 1, 0, 1, 1e-6, k1);
     show("hcubature, 1 dimension, 1 to 0", hcubature, f_kink, 0, 1, 1, 1, 0, 1e-6, -k1);
     show("hcubature, 2 dimensions, 1 to 0", hcubature, f_kink, 0, 2, 1, 1, 0, 1e-4, k1 * k1);
     show("hcubature, 3 dimensions, 1 to 0", hcubature, f_kink, 0, 3, 1, 1, 0, 1e-2, -k1 * k1 * k1);
     show("pcubature, 1 dimension, 1 to 0", pcubature, f_kink, 0, 1, 1, 1, 0, 1e-3, -k1);

     printf("\n4. ERROR_PAIRED when both values are negative\n");
     show("hcubature, both positive", hcubature, f_pair, &plus, 1, 2, 0, 1, 1e-6, 1 - exp(-1));
     show("hcubature, both negative", hcubature, f_pair, &minus, 1, 2, 0, 1, 1e-6, exp(-1) - 1);
     show("pcubature, both positive", pcubature, f_pair, &plus, 1, 2, 0, 1, 1e-6, 1 - exp(-1));
     show("pcubature, both negative", pcubature, f_pair, &minus, 1, 2, 0, 1, 1e-6, exp(-1) - 1);

     printf("\n5. p (1+x)^(-1-p) on (0,Inf): infinity at t = 1 (README) or at t = 0\n");
     for (p = 0.1; p < 1.15; p += 0.2) {
	  char s[60];
	  sprintf(s, "p = %.1f, x = t/(1-t)", p);
	  show(s, hcubature, f_one, &p, 1, 1, 0, 1, 1e-8, 1);
	  sprintf(s, "p = %.1f, x = (1-t)/t", p);
	  show(s, hcubature, f_zero, &p, 1, 1, 0, 1, 1e-8, 1);
     }

     printf("\n6. sqrt(1.2-x) on (1,1.2), which is NaN beyond the upper limit\n");
     p = 1.2;
     show("hcubature", hcubature, f_edge, &p, 1, 1, 1, 1.2, 1e-3, (2. / 3) * pow(0.2, 1.5));
     show("pcubature", pcubature, f_edge, &p, 1, 1, 1, 1.2, 1e-3, (2. / 3) * pow(0.2, 1.5));

     printf("\n7. Many dimensions or integrands, each in its own process\n");
     many("hcubature, 64 dimensions", hcubature, 64, 1);
     many("pcubature, 64 dimensions", pcubature, 64, 1);
     /* 2 regions * 1049417 points * 2047 numbers = 2^32 + 1345902 */
     many("hcubature, 20 dimensions, 2027 integrands", hcubature, 20, 2027);

     printf("\n8. pcubature with maxEval = 100 in 6 dimensions, where the first grid has 729 points\n");
     {
	  double a[6] = {0, 0, 0, 0, 0, 0}, b[6] = {1, 1, 1, 1, 1, 1}, val, err;
	  n = 0;
	  pcubature(1, f_kink, 0, 6, a, b, 100, 0, 1e-6, ERROR_INDIVIDUAL, &val, &err);
	  printf("evaluations %lu\n", (unsigned long) n);
     }

     printf("\n9. hcubature in 3 dimensions, with an integrand that stops it after 1000 evaluations\n");
     {
	  double a[3] = {0, 0, 0}, b[3] = {1, 1, 1}, val, err, m = megabytes();
	  int code = 0;
	  for (i = 0; i < 20000; ++i) {
	       n = 0;
	       code = hcubature(1, f_stop, 0, 3, a, b, 0, 0, 1e-9, ERROR_INDIVIDUAL, &val, &err);
	  }
	  printf("return %d, memory in use after 20000 calls: %.0f MB more than before\n", code, megabytes() - m);
     }

     return 0;
}
