/*
 * compute_traces.c — Exact alternating-projector Frobenius traces for:
 *   (1) 4-edge equal-mass sunset K3 X_s (s in {5, 11, -1, 1}), p <= 3000
 *   (2) 5-edge equal-mass sunset CY3 X_s (s in {5, -7, 17}), p <= 3000,
 *       plus F_{p^2} traces a_{p^2}(W_s) for p <= 53.
 *
 * Uses the proved Chebyshev-Kloosterman moment identities:
 *   n=4: a_p(M_s) = (1/p^2) * [ -(p+1) + sum_{c=1}^{p-1} (K_p(c)^4 - 3 p K_p(c)^2 + p^2) K_p(c s) ]
 *   n=5: -a_q(W_s) = (1/q^2) * [ (q+1) + sum_{c in F_q^*} (K_q(c)^5 - 4 q K_q(c)^3 + 3 q^2 K_q(c)) K_q(c s) ]
 *
 * Outputs JSON to stdout. Aborts if any rounded trace deviates from an integer by >= 1e-3.
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846264338327950288
#endif

static int is_prime(int n) {
    if (n < 2) return 0;
    for (int d = 2; d * d <= n; d++)
        if (n % d == 0) return 0;
    return 1;
}

static int mod_pow(int a, int e, int p) {
    long long r = 1, b = a % p;
    if (b < 0) b += p;
    while (e > 0) {
        if (e & 1) r = (r * b) % p;
        b = (b * b) % p;
        e >>= 1;
    }
    return (int)r;
}

static long long check_round(double val, const char *ctx, int p, int s) {
    long long r = llround(val);
    if (fabs(val - (double)r) >= 1e-3) {
        fprintf(stderr, "Integrality check failed in %s (p=%d, s=%d): val=%.10f, nearest=%lld\n",
                ctx, p, s, val, r);
        exit(1);
    }
    return r;
}

/* Compute Kloosterman sums K_p(c) for c = 0..p-1 */
static void kl_fp(int p, double *K) {
    double *cos_t = (double *)malloc(sizeof(double) * p);
    int *invs = (int *)malloc(sizeof(int) * p);
    double twopi_p = 2.0 * M_PI / (double)p;
    for (int k = 0; k < p; k++) cos_t[k] = cos(twopi_p * k);
    invs[0] = 0;
    for (int x = 1; x < p; x++) invs[x] = mod_pow(x, p - 2, p);

    K[0] = -1.0;
    for (int c = 1; c < p; c++) {
        double sum = 0.0;
        for (int x = 1; x < p; x++) {
            int idx = (int)(((long long)c * x + invs[x]) % p);
            sum += cos_t[idx];
        }
        K[c] = sum;
    }
    free(cos_t);
    free(invs);
}

/* Compute F_{p^2} Kloosterman sums K_{p^2}(c) for c in F_{p^2} = F_p[t]/(t^2 - nr) */
static void kl_fp2(int p, int *nr_out, double *K) {
    /* Find quadratic non-residue nr mod p (p odd prime) */
    int nr = 2;
    while (mod_pow(nr, (p - 1) / 2, p) == 1) nr++;
    *nr_out = nr;

    int q = p * p;
    double *cos_t = (double *)malloc(sizeof(double) * p);
    double twopi_p = 2.0 * M_PI / (double)p;
    for (int k = 0; k < p; k++) cos_t[k] = cos(twopi_p * k);

    int *invs_p = (int *)malloc(sizeof(int) * p);
    invs_p[0] = 0;
    for (int x = 1; x < p; x++) invs_p[x] = mod_pow(x, p - 2, p);

    /* Precompute (x0, x1) -> inverse (y0, y1) in F_{p^2} = F_p[t]/(t^2 - nr).
     * (x0 + x1 t)^{-1} = (x0 - x1 t) / (x0^2 - nr * x1^2).
     * Trace(a + b t) = 2 a mod p.
     */
    int *inv0 = (int *)malloc(sizeof(int) * q);
    int *inv1 = (int *)malloc(sizeof(int) * q);
    int *tr_inv = (int *)malloc(sizeof(int) * q);
    inv0[0] = inv1[0] = tr_inv[0] = 0;
    for (int x0 = 0; x0 < p; x0++) {
        for (int x1 = 0; x1 < p; x1++) {
            int idx = x0 * p + x1;
            if (idx == 0) continue;
            int norm = (x0 * x0 - nr * x1 * x1) % p;
            if (norm < 0) norm += p;
            int inv_n = invs_p[norm];
            int y0 = (x0 * inv_n) % p;
            int y1 = ((-x1 % p + p) * inv_n) % p;
            inv0[idx] = y0;
            inv1[idx] = y1;
            tr_inv[idx] = (2 * y0) % p;
        }
    }

    K[0] = -1.0;
    for (int c0 = 0; c0 < p; c0++) {
        for (int c1 = 0; c1 < p; c1++) {
            int cidx = c0 * p + c1;
            if (cidx == 0) continue;
            double sum = 0.0;
            /* Tr(c * x) = 2 * (c0*x0 + nr*c1*x1) mod p */
            int a0 = (2 * c0) % p;
            int a1 = (2 * nr * c1) % p;
            for (int x0 = 0; x0 < p; x0++) {
                int base = (a0 * x0) % p;
                int xidx_base = x0 * p;
                for (int x1 = 0; x1 < p; x1++) {
                    int xidx = xidx_base + x1;
                    if (xidx == 0) continue;
                    int tr = (base + a1 * x1 + tr_inv[xidx]) % p;
                    sum += cos_t[tr];
                }
            }
            K[cidx] = sum;
        }
    }

    free(cos_t);
    free(invs_p);
    free(inv0);
    free(inv1);
    free(tr_inv);
}

static long long trace_4eq_fp(int p, int s, const double *K) {
    int sm = ((s % p) + p) % p;
    double p_d = (double)p;
    double p2_d = p_d * p_d;
    double tot = -(p_d + 1.0);
    for (int c = 1; c < p; c++) {
        double k = K[c];
        double k2 = k * k;
        double P4 = k2 * k2 - 3.0 * p_d * k2 + p2_d;
        int cs = (int)(((long long)c * sm) % p);
        tot += P4 * K[cs];
    }
    return check_round(tot / p2_d, "trace_4eq_fp", p, s);
}

static long long trace_5eq_fp(int p, int s, const double *K) {
    int sm = ((s % p) + p) % p;
    double p_d = (double)p;
    double p2_d = p_d * p_d;
    double tot = (p_d + 1.0);
    for (int c = 1; c < p; c++) {
        double k = K[c];
        double k2 = k * k;
        double P5 = k * (k2 * k2 - 4.0 * p_d * k2 + 3.0 * p2_d);
        int cs = (int)(((long long)c * sm) % p);
        tot += P5 * K[cs];
    }
    /* Returns a_p(W_s) = -tr_torus */
    return -check_round(tot / p2_d, "trace_5eq_fp", p, s);
}

static long long trace_5eq_fp2(int p, int s, const double *K) {
    int sm = ((s % p) + p) % p;
    double q_d = (double)(p * p);
    double q2_d = q_d * q_d;
    double tot = (q_d + 1.0);
    for (int c0 = 0; c0 < p; c0++) {
        int cs0 = (c0 * sm) % p;
        for (int c1 = 0; c1 < p; c1++) {
            int cidx = c0 * p + c1;
            if (cidx == 0) continue;
            int cs1 = (c1 * sm) % p;
            double k = K[cidx];
            double k2 = k * k;
            double P5 = k * (k2 * k2 - 4.0 * q_d * k2 + 3.0 * q2_d);
            tot += P5 * K[cs0 * p + cs1];
        }
    }
    /* Returns a_{p^2}(W_s) = -tr_torus */
    return -check_round(tot / q2_d, "trace_5eq_fp2", p, s);
}

int main(int argc, char **argv) {
    int max_p = (argc > 1) ? atoi(argv[1]) : 3000;
    int max_p2 = (argc > 2) ? atoi(argv[2]) : 53;

    int s4[4] = {5, 11, -1, 1};
    int s5[3] = {5, -7, 17};

    double *K = (double *)malloc(sizeof(double) * (max_p + 1));

    printf("{\n");
    printf("  \"max_p\": %d,\n", max_p);
    printf("  \"max_p2\": %d,\n", max_p2);

    /* Collect primes */
    int *primes = (int *)malloc(sizeof(int) * max_p);
    int np = 0;
    for (int p = 2; p <= max_p; p++) {
        if (is_prime(p)) primes[np++] = p;
    }

    long long **a4 = (long long **)malloc(sizeof(long long *) * 4);
    for (int i = 0; i < 4; i++) a4[i] = (long long *)calloc(np, sizeof(long long));
    long long **a5 = (long long **)malloc(sizeof(long long *) * 3);
    for (int i = 0; i < 3; i++) a5[i] = (long long *)calloc(np, sizeof(long long));

    for (int idx = 0; idx < np; idx++) {
        int p = primes[idx];
        kl_fp(p, K);
        for (int i = 0; i < 4; i++) {
            int s = s4[i];
            if ((long long)s * (s - 4) * (s - 16) % p != 0)
                a4[i][idx] = trace_4eq_fp(p, s, K);
        }
        for (int i = 0; i < 3; i++) {
            int s = s5[i];
            if ((long long)s * (s - 1) * (s - 9) * (s - 25) % p != 0)
                a5[i][idx] = trace_5eq_fp(p, s, K);
        }
    }

    printf("  \"k3_4edge\": {\n");
    for (int i = 0; i < 4; i++) {
        int s = s4[i];
        printf("    \"%d\": {", s);
        int first = 1;
        for (int idx = 0; idx < np; idx++) {
            int p = primes[idx];
            if ((long long)s * (s - 4) * (s - 16) % p == 0) continue;
            if (!first) printf(",");
            printf("\"%d\":%lld", p, a4[i][idx]);
            first = 0;
        }
        printf("}%s\n", (i < 3) ? "," : "");
    }
    printf("  },\n");

    printf("  \"cy3_5edge_ap\": {\n");
    for (int i = 0; i < 3; i++) {
        int s = s5[i];
        printf("    \"%d\": {", s);
        int first = 1;
        for (int idx = 0; idx < np; idx++) {
            int p = primes[idx];
            if ((long long)s * (s - 1) * (s - 9) * (s - 25) % p == 0) continue;
            if (!first) printf(",");
            printf("\"%d\":%lld", p, a5[i][idx]);
            first = 0;
        }
        printf("}%s\n", (i < 2) ? "," : "");
    }
    printf("  },\n");

    /* Compute F_{p^2} traces for odd primes p <= max_p2 */
    printf("  \"cy3_5edge_ap2\": {\n");
    long long a5_p2[3][100];
    int p2_list[100], np2 = 0;
    for (int idx = 0; idx < np; idx++) {
        int p = primes[idx];
        if (p == 2 || p > max_p2) continue;
        p2_list[np2] = p;
        double *K2 = (double *)malloc(sizeof(double) * p * p);
        int nr;
        kl_fp2(p, &nr, K2);
        for (int i = 0; i < 3; i++) {
            int s = s5[i];
            if ((long long)s * (s - 1) * (s - 9) * (s - 25) % p != 0)
                a5_p2[i][np2] = trace_5eq_fp2(p, s, K2);
            else
                a5_p2[i][np2] = 0;
        }
        free(K2);
        np2++;
    }
    for (int i = 0; i < 3; i++) {
        int s = s5[i];
        printf("    \"%d\": {", s);
        int first = 1;
        for (int j = 0; j < np2; j++) {
            int p = p2_list[j];
            if ((long long)s * (s - 1) * (s - 9) * (s - 25) % p == 0) continue;
            if (!first) printf(",");
            printf("\"%d\":%lld", p, a5_p2[i][j]);
            first = 0;
        }
        printf("}%s\n", (i < 2) ? "," : "");
    }
    printf("  }\n");
    printf("}\n");

    free(K);
    free(primes);
    for (int i = 0; i < 4; i++) free(a4[i]);
    free(a4);
    for (int i = 0; i < 3; i++) free(a5[i]);
    free(a5);
    return 0;
}
