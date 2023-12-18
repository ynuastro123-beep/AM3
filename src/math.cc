#include "AM3/math.h"
#include "AM3/consts.h"
#include "AM3/global_defs.h"


#include <cmath>
#include <gsl/gsl_sf_bessel.h>

double beta(double g, double REG)
{
    if (g < 10.0)
        return sqrt(1.0 - (1.0 / (g * g)) + REG);
    else
        return 1.0 - 0.5 / g / g * (1.0 + 0.25 / g / g);
}

int signf(int a)
{
    if (a % 2 == 0)
        return 1;
    else
        return -1;
}

double bessel_k13(double x)
{
    if (x > 700.0)
        return 0.0;
    else
        return gsl_sf_bessel_Knu(1.0 / 3.0, x);
}

double bessel_k43(double x)
{
    if (x > 700.0)
        return 0.0;
    else
        return gsl_sf_bessel_Knu(4.0 / 3.0, x);
}

double int_bk53l(double x)
{
    return (1.253314 + 0.139338 / x) / (exp(x) * sqrt(x));
}

double int_bk53m(double x)
{
    double yi = log(x), yf = log(10.0), result = 0.0, y = yi;
    while (y < yf)
    {
        result += exp(y) * gsl_sf_bessel_Knu(5.0 / 3.0, exp(y)) * 0.01 * (yf - yi);
        y += 0.01 * (yf - yi);
    }
    return result + 0.0000192;
}

double int_bk53s(double x)
{
    return 2.14953 * pow(x, -0.66666667) - 0.142393 * pow(x, 2.66666667) - 1.814;
}

double int_bessel_k53(double x)
{
    if (x > 10.0)
        return int_bk53l(x);
    else if (x <= 10.0 && x > 0.001)
        return int_bk53m(x);
    else
        return int_bk53s(x);
}



double polylog(double z)
{
    //actually =Li(-z)

    z = -z;
    double z1 = z - 1.0;
    if (z1 < 0.0)
    {
        double a = 0.0;
        for (int n = 1; n < 50; n++)
        {
            a += signf(n) * pow(z, n) / (n * n);
        }
        return a;
    }
    else if (z1 > 0.0 && z < 10.0)
    {
        double b = mathpi * mathpi / 12.0; //pi^2/12 ;int from 0 to 1;
        double z2 = 0.01 * z1;
        for (int m = 1; m < 100; m++)
        {
            b += z2 * log(2.0 + m * z2) / (1.0 + m * z2);
        } //int from 1 to z
        return -b;
    }
    else
        return -0.5 * log(z) * log(z) - 1.6;
}

void number_split(int *i, double *r, double x, double dlnE)
{
    //output, output, input

    if (x > 0.0)
    {

        (*i) = (int)floor(x);
        (*r) = x - 1.0 * (*i);
        (*r) += 0.5 * (*r) * (1.0 - (*r)) * dlnE;
    }

    else if (x < 0.0)
    {
        (*i) = (int)floor(x);
        (*r) = x - 1.0 * (*i);
        (*r) += 0.5 * (*r) * (1.0 - (*r)) * dlnE;
    }

    else
    {
        (*i) = 0;
        (*r) = 0.0;
    }
}


