/**
 * @file math.h
 * @date 2023-04-13
 * Commonly used math functions, such as Bessel functions, are defined.
 * 
 */
#ifndef MATH_H
#define MATH_H

double beta(double g, double REG); //!< Convert Lorentz factor gamma to beta = velocity/light speed

int signf(int a); //!< Discriminate the parity of an integer a: return 1 (-1) if even (odd)

double bessel_k13(double x); //!< Compute modified Bessel function of fractional order 1/3

double bessel_k43(double x); //!< Compute modified Bessel function of fractional order 4/3

double int_bk53l(double x); //!< Calculate asymptotic approximation of the integral of modified Bessel function of fractional order 5/3 from x to infinity, for x > 10

double int_bk53m(double x); //!< Compute the integral of modified Bessel function of fractional order 5/3 from x to infinity, for 0.001 < x < 10

double int_bk53s(double x); //!< Calculate asymptotic approximation of the integral of modified Bessel function of fractional order 5/3 from x to infinity, for x < 0.001

double int_bessel_k53(double x); //!< Compute the integral of modified Bessel function of fractional order 5/3 from x to infinity, for all x > 0

double polylog(double z); //!< Compute polylogarithm of order 2 and argument -z, = Li_2(-z)

void number_split(int *i, double *r, double x, double dlnE); //!< Split the integer (*i) and fractional (*r) parts of x [double].


/** Runge-Kutta 1d integration template function
*/
template <typename... tn>
double rk4_1d(double (*Func)(double, tn... args), double x_lower,
              double x_upper, const int N_INTG, tn... args) {
  const double diff_x = (x_upper - x_lower) / N_INTG;

  double x = x_lower;
  double y = 0.0;

  for (int i = 0; i < N_INTG; i++) {
    double val_k1 = Func(x, args...);
    double val_k2 = Func(x + 0.5 * diff_x, args...);
    double val_k4 = Func(x + 1.0 * diff_x, args...);

    y += (1.0 / 6.0) * (val_k1 + val_k4) + (2.0 / 3.0) * val_k2;
    x += diff_x;
  }

  y *= diff_x;

  return y;
}

#endif