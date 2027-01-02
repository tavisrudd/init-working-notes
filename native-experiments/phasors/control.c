// Independent FLINT front end for truncated series over the same prime.
#include <flint/nmod_poly.h>
#include <stdint.h>
#include <stdlib.h>
#define P 998244353UL

void series(uint64_t *out, const uint64_t *inv, long n, const uint64_t *copies, int logs) {
    nmod_poly_t f, g, prod, tmp;
    nmod_poly_init2(f, P, n);
    nmod_poly_init2(g, P, n);
    nmod_poly_init2(prod, P, n);
    nmod_poly_init2(tmp, P, n);
    if (logs) {
        ulong v=1;
        nmod_poly_one(f);
        for (long k=1;k<n;k++) {
            v=v*inv[k]%P*inv[k]%P;
            nmod_poly_set_coeff_ui(f,k,v);
        }
        nmod_poly_log_series(g,f,n);
        ulong t=1,u=1;
        for (long k=1;k<n;k++) {
            t=t*4%P;
            u=u*9%P;
            ulong scale=(copies[0]+copies[1]*t+copies[2]*u)%P;
            nmod_poly_set_coeff_ui(tmp,k,nmod_poly_get_coeff_ui(g,k)*scale%P);
        }
        nmod_poly_exp_series(prod,tmp,n);
    } else {
        nmod_poly_one(prod);
        for (ulong j=0;j<3;j++) {
            if (!copies[j]) continue;
            ulong v=1;
            nmod_poly_one(f);
            for (long k=1;k<n;k++) {
                ulong step=inv[k]*(j+1)%P;
                v=v*step%P*step%P;
                nmod_poly_set_coeff_ui(f,k,v);
            }
            nmod_poly_pow_trunc(g,f,copies[j],n);
            if (nmod_poly_is_one(prod)) {
                nmod_poly_swap(prod,g);
            } else {
                nmod_poly_mullow(tmp,prod,g,n);
                nmod_poly_swap(prod,tmp);
            }
        }
    }
    ulong fact=1;
    out[0]=1;
    for (long k=1;k<n;k++) {
        fact=fact*k%P;
        out[k]=nmod_poly_get_coeff_ui(prod,k)*fact%P*fact%P;
    }
    nmod_poly_clear(tmp);
    nmod_poly_clear(prod);
    nmod_poly_clear(g);
    nmod_poly_clear(f);
}

// An equal multiplicity permits both arms to rescale a single power.
void reuse(uint64_t *out, const uint64_t *inv, long n, long copies, long groups, int supplied) {
    nmod_poly_t base, f, prod, tmp;
    nmod_poly_init2(base, P, n);
    nmod_poly_init2(f, P, n);
    nmod_poly_init2(prod, P, n);
    nmod_poly_init2(tmp, P, n);
    if (supplied) {
        for (long k=0;k<n;k++) nmod_poly_set_coeff_ui(base,k,out[k]);
    } else {
        nmod_poly_one(f);
        ulong v=1;
        for (long k=1;k<n;k++) {
            v=v*inv[k]%P*inv[k]%P;
            nmod_poly_set_coeff_ui(f,k,v);
        }
        nmod_poly_pow_trunc(base,f,copies,n);
    }
    nmod_poly_set(prod,base);
    for (long j=2;j<=groups;j++) {
        ulong power=1;
        for (long k=0;k<n;k++) {
            nmod_poly_set_coeff_ui(f,k,nmod_poly_get_coeff_ui(base,k)*power%P);
            power=power*j*j%P;
        }
        nmod_poly_mullow(tmp,prod,f,n);
        nmod_poly_swap(prod,tmp);
    }
    ulong fact=1;
    out[0]=1;
    for (long k=1;k<n;k++) {
        fact=fact*k%P;
        out[k]=nmod_poly_get_coeff_ui(prod,k)*fact%P*fact%P;
    }
    nmod_poly_clear(tmp);
    nmod_poly_clear(prod);
    nmod_poly_clear(f);
    nmod_poly_clear(base);
}
