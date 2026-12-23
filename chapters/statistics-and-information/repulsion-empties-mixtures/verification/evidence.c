/* Evidence of a two-component Gaussian mixture on the line, by deterministic quadrature. No Monte Carlo integration.

   Model: (1-a) N(s,1) + a N(t,1), a <= 1/2, with s and t in [-3,3]. Truth: N(0,1).
   Data: n observations, given as counts on a lattice of step 0.1 on [-10,10], from a seeded generator.
   Output: the integral E1 of the one-component likelihood ratio over its mean, then for each point of a grid in log a
   the integrals D_beta(a) of the likelihood ratio times |t-s|^beta over s and t, for beta = 0 and 2.
   The grid in t is geometric, |t| from 1e-4 to 3. For each t the grid in s covers seven posterior standard deviations
   on each side of the maximum.

   usage: evidence LOG10_N SEED */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#define CELLS 201
#define T_POINTS 100
#define S_POINTS 19
#define WEIGHTS 111
static const double PI = 3.14159265358979323846;

static uint64_t state[2];
static uint64_t next(void) {
    uint64_t a = state[0], b = state[1];
    state[0] = b;
    a ^= a << 23;
    state[1] = a ^ b ^ (a >> 17) ^ (b >> 26);
    return state[1] + b;
}
/* Each cell has its own stream, so that data sets with one seed and different n are coupled. */
static void start(int seed, int cell) {
    state[0] = 88172645463325252ULL + seed * 7919ULL + cell * 1000003ULL;
    state[1] = 362436069ULL * (seed + 1) + cell * 69069ULL;
    for (int i = 0; i < 50; i++) next();
}
static double uniform(void) { return ((next() >> 11) + 0.5) / 9007199254740992.0; }
static double normal(void) {
    double r = sqrt(-2 * log(uniform()));
    return r * cos(2 * PI * uniform());
}
/* Binomial count: by inversion for a small mean, else a normal value with a skewness correction. */
static double binomial(double n, double p) {
    if (n <= 0 || p <= 0) return 0;
    if (p >= 1) return n;
    if (p > 0.5) return n - binomial(n, 1 - p);
    double mean = n * p;
    if (mean < 200) {
        double q = pow(1 - p, n), u = uniform(), sum = q, k = 0, odds = p / (1 - p);
        while (u > sum && k < n) {
            k++;
            q *= odds * (n - k + 1) / k;
            sum += q;
            if (q < 1e-300 && k > mean) break;
        }
        return k;
    }
    double z = normal(), k = floor(mean + sqrt(mean * (1 - p)) * z + (1 - 2 * p) * (z * z - 1) / 6 + 0.5);
    return k < 0 ? 0 : (k > n ? n : k);
}

int main(int argc, char **argv) {
    if (argc != 3) return 2;
    double n = floor(pow(10, atof(argv[1])) + 0.5);
    int seed = atoi(argv[2]);
    static double x[CELLS], count[CELLS], light[CELLS];
    double left = n, mass = 1, mean = 0;
    int cells = 0;
    for (int j = 0; j < CELLS; j++) {
        double y = -10 + 0.1 * j, p = exp(-y * y / 2) * 0.1 / sqrt(2 * PI);
        start(seed, j);
        double c = binomial(left, p / mass > 1 ? 1 : p / mass);
        left -= c;
        mass = mass - p < 1e-300 ? 1e-300 : mass - p;
        if (c > 0) {
            x[cells] = y;
            count[cells++] = c;
            mean += y * c;
        }
    }
    mean /= n;
    printf("%.10e\n", exp(n * mean * mean / 2) * sqrt(2 * PI / n));

    double low = log(1e-4), step = (log(3.0) - low) / (T_POINTS - 1);
    for (int k = 0; k < WEIGHTS; k++) {
        double log_a = log(0.5) - k * 0.25, a = exp(log_a), d0 = 0, d2 = 0;
        for (int sign = -1; sign <= 1; sign += 2)
            for (int i = 0; i < T_POINTS; i++) {
                double t = sign * exp(low + i * step);
                double weight = fabs(t) * step * (i == 0 || i == T_POINTS - 1 ? 0.5 : 1);
                for (int j = 0; j < cells; j++) light[j] = a * exp(t * x[j] - t * t / 2);
                double width = 1 / sqrt(n * (1 - a)), h = 14 * width / (S_POINTS - 1);
                double centre = (mean - a * t) / (1 - a);
                for (int it = 0; it < 25; it++) { /* fixed point of the likelihood equation for s */
                    double top = 0, bottom = 0;
                    for (int j = 0; j < cells; j++) {
                        double f = (1 - a) * exp(centre * x[j] - centre * centre / 2), r = f / (f + light[j]);
                        top += count[j] * r * x[j];
                        bottom += count[j] * r;
                    }
                    double moved = fabs(top / bottom - centre);
                    centre = top / bottom;
                    if (moved < 0.03 * width) break;
                }
                for (int q = 0; q < S_POINTS; q++) {
                    double s = centre - 7 * width + q * h, sum = 0;
                    if (fabs(s) > 3) continue;
                    for (int j = 0; j < cells; j++)
                        sum += count[j] * log1p((1 - a) * expm1(s * x[j] - s * s / 2) + (light[j] - a));
                    double value = exp(sum) * weight * h;
                    d0 += value;
                    d2 += value * (t - s) * (t - s);
                }
            }
        printf("%.10f %.10e %.10e\n", log_a, d0, d2);
    }
    return 0;
}
