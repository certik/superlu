/* printf reference output for the superlu_fmt check (see fmt_f.f90). */
#include <stdio.h>
#include <math.h>
#include <float.h>

int main(void)
{
    double v[] = {0.0, -0.0, 1.0, -1.0, 0.5, 0.125, 2.5, 1.5, 0.1, 1.0/3.0,
                  123456.789, -9.87654321e-5, 9.9999995e-5, 0.000123456,
                  1e15, 1e16, 123456789012.0, 1e100, -1e-300, 4.9e-324,
                  DBL_MAX, DBL_MIN, 999999.5, 9.5, 0.95, 99.995, 1e-5,
                  NAN, -NAN, INFINITY, -INFINITY};
    int iv[] = {0, -5, 7, 123, -2147483647, 2147483647};
    int n = sizeof(v) / sizeof(v[0]), i;
    for (i = 0; i < n; ++i) {
        double x = v[i];
        printf("[%e][%.3e][%.0e][%12.4e][%-12.2e]\n", x, x, x, x, x);
        printf("[%f][%.2f][%.0f][%8.2f][%-10.3f]\n", x, x, x, x, x);
        printf("[%g][%.3g][%.10g][%.17g][%12g][%-12g][%.0g][%.1g]\n", x, x, x, x, x, x, x, x);
    }
    for (i = 0; i < 6; ++i)
        printf("[%d][%2d][%6d][%-6d][%lld]\n", iv[i], iv[i], iv[i], iv[i], (long long) iv[i] * 3);
    printf("[%6s][%-6s][%2s][%s]\n", "dmach", "ab", "toolong", "");
    return 0;
}
