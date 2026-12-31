/*
 * m7_oracle.c -- Fast OpenMP Stickelberger/discriminant evaluator for the n=7
 * sample-skewness Mobius sum:
 *   M_7(c, b4; p) = sum_{b3,b2,b1,b0 in F_p} mu_{F_p[T]}(T^7 + c T^5 + b4 T^4 + b3 T^3 + b2 T^2 + b1 T + b0).
 *
 * Uses Stickelberger's identity -mu(P) = chi_2(disc_T(P)) via the Euclidean
 * resultant algorithm over F_p[T] and T -> -T symmetry at b4 = 0.
 *
 * Compile: gcc -O3 -fopenmp m7_oracle.c -o m7_oracle
 * Run:     ./m7_oracle 71
 */
#include <stdio.h>
#include <stdlib.h>
#include <omp.h>

static int mod_pow(long long a, long long e, int m) {
    long long r = 1;
    a %= m;
    if (a < 0) a += m;
    while (e > 0) {
        if (e & 1) r = (r * a) % m;
        a = (a * a) % m;
        e >>= 1;
    }
    return (int)r;
}

static inline int chi2_disc_deg7(int p, const int *inv_tab, const int *leg_tab,
                                 int c, int b4, int b3, int b2, int b1, int b0) {
    int A[8] = {b0, b1, b2, b3, b4, c, 0, 1};
    int B[8] = {b1, (2 * b2) % p, (3 * b3) % p, (4 * b4) % p, (5 * c) % p, 0, 7 % p, 0};
    int dA = 7, dB = 6, sign = -1, res_chi = 1;
    while (dB > 0) {
        int lcB = B[dB];
        int inv_lcB = inv_tab[lcB];
        int rA[8];
        for (int i = 0; i <= dA; i++) rA[i] = A[i];
        int cur = dA;
        while (cur >= dB) {
            int coeff = rA[cur];
            if (coeff != 0) {
                int q = (coeff * inv_lcB) % p;
                int shift = cur - dB;
                for (int i = 0; i < dB; i++) {
                    int v = (rA[shift + i] - q * B[i]) % p;
                    if (v < 0) v += p;
                    rA[shift + i] = v;
                }
                rA[cur] = 0;
            }
            cur--;
        }
        int dR = dB - 1;
        while (dR >= 0 && rA[dR] == 0) dR--;
        if (dR < 0) return 0;
        if ((dA & 1) && (dB & 1)) sign = -sign;
        if ((dA - dR) & 1) res_chi *= leg_tab[lcB];
        for (int i = 0; i <= dB; i++) A[i] = B[i];
        dA = dB;
        for (int i = 0; i <= dR; i++) B[i] = rA[i];
        dB = dR;
    }
    if (dA & 1) res_chi *= leg_tab[B[0]];
    return res_chi * ((sign == 1) ? 1 : leg_tab[p - 1]);
}

static long long compute_M7_s0(int p, const int *inv_tab, const int *leg_tab, int c) {
    long long sum_chi = 0;
    #pragma omp parallel for reduction(+:sum_chi) schedule(dynamic, 1)
    for (int b3 = 0; b3 < p; b3++) {
        long long local = 0;
        for (int b1 = 0; b1 < p; b1++) {
            local += chi2_disc_deg7(p, inv_tab, leg_tab, c, 0, b3, 0, b1, 0);
            for (int b0 = 1; b0 <= (p - 1) / 2; b0++)
                local += 2 * chi2_disc_deg7(p, inv_tab, leg_tab, c, 0, b3, 0, b1, b0);
            for (int b2 = 1; b2 <= (p - 1) / 2; b2++)
                for (int b0 = 0; b0 < p; b0++)
                    local += 2 * chi2_disc_deg7(p, inv_tab, leg_tab, c, 0, b3, b2, b1, b0);
        }
        sum_chi += local;
    }
    return -sum_chi;
}

static long long compute_M7_gen(int p, const int *inv_tab, const int *leg_tab, int c, int b4) {
    long long sum_chi = 0;
    #pragma omp parallel for reduction(+:sum_chi) schedule(dynamic, 1)
    for (int b3 = 0; b3 < p; b3++) {
        long long local = 0;
        for (int b2 = 0; b2 < p; b2++)
            for (int b1 = 0; b1 < p; b1++)
                for (int b0 = 0; b0 < p; b0++)
                    local += chi2_disc_deg7(p, inv_tab, leg_tab, c, b4, b3, b2, b1, b0);
        sum_chi += local;
    }
    return -sum_chi;
}

int main(int argc, char **argv) {
    int max_p = 71;
    if (argc > 1) max_p = atoi(argv[1]);
    int primes[] = {11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
                    67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127};
    int nprimes = sizeof(primes) / sizeof(primes[0]);
    printf("p,M7_0,M7_half,M7_ghalf,TrY4_over_p,TrVm_over_p\n");
    for (int i = 0; i < nprimes; i++) {
        int p = primes[i];
        if (p > max_p) break;
        int inv_tab[256], leg_tab[256];
        inv_tab[0] = 0; leg_tab[0] = 0;
        for (int a = 1; a < p; a++) {
            inv_tab[a] = mod_pow(a, p - 2, p);
            leg_tab[a] = (mod_pow(a, (p - 1) / 2, p) == 1) ? 1 : -1;
        }
        int c1 = (p - 1) / 2;
        int g = 2; while (leg_tab[g] == 1) g++;
        int c2 = (int)((1LL * c1 * g) % p);
        long long m0 = (p <= 23) ? compute_M7_s0(p, inv_tab, leg_tab, 0) : -1;
        long long m1 = compute_M7_s0(p, inv_tab, leg_tab, c1);
        long long m2 = compute_M7_s0(p, inv_tab, leg_tab, c2);
        long long tr_Y4 = -(m1 + m2) / 2;
        long long tr_Vm = -(m1 - m2) / 2;
        printf("%d,%lld,%lld,%lld,%lld,%lld\n", p, m0, m1, m2, tr_Y4 / p, tr_Vm / p);
        fflush(stdout);
    }
    if (max_p >= 23) {
        printf("# s=1 check (b4 = -1/3 mod p)\n");
        int ps_s1[] = {11, 13, 17, 19, 23};
        for (int i = 0; i < 5; i++) {
            int p = ps_s1[i];
            int inv_tab[256], leg_tab[256];
            inv_tab[0] = 0; leg_tab[0] = 0;
            for (int a = 1; a < p; a++) {
                inv_tab[a] = mod_pow(a, p - 2, p);
                leg_tab[a] = (mod_pow(a, (p - 1) / 2, p) == 1) ? 1 : -1;
            }
            int c1 = (p - 1) / 2;
            int b4 = (p - inv_tab[3]) % p;
            long long ms = compute_M7_gen(p, inv_tab, leg_tab, c1, b4);
            printf("s1,%d,%lld,%lld\n", p, ms, ms / p);
        }
    }
    return 0;
}
