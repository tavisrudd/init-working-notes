/* Independent check of Lemma "Few paths".  Hook for gentourng 1.5 (nauty 2.9.3, B. D. McKay), which generates one tournament of
   each isomorphism type by canonical augmentation.  It uses no strong-deletion lemma: strong or not, every tournament with H > B is
   cut, because H does not fall when a vertex is added.  H is found by listing the Hamiltonian paths one by one, stopping at B + 1.
   Printed at the end, for the full order maxn: number with H <= B; strong ones and their least H; strong ones with all in- and
   out-degrees at least 2 and their least H.
   Build: see enumerate.sh.  B from the environment, 1000 if unset. */
#include "gtools.h"
static long cap, all_, st_, good_, mins = 1 << 30, ming = 1 << 30, tops;
static unsigned o[16]; static int N; static long cnt;
static void walk(int v, unsigned left) {
    if (!left) { cnt++; return; }
    for (unsigned r = left & o[v]; r && cnt <= cap; r &= r - 1) { int w = __builtin_ctz(r); walk(w, left & ~(1u << w)); }
}
static unsigned closure(int back) {
    unsigned s = 1, t = 0;
    while (s != t) { t = s;
        for (int v = 0; v < N; v++) for (int w = 0; w < N; w++)
            if (v != w && (s >> v & 1) && (back ? (o[w] >> v & 1) : (o[v] >> w & 1))) s |= 1u << w; }
    return s;
}
static void report(void) {
    printf("n %d H<=%ld: %ld ; strong %ld least %ld ; strong with all semidegrees >= 2: %ld least %ld\n", (int)tops, cap, all_, st_, mins, good_, ming);
}
int prune_paths(graph *g, int n, int maxn) {
    if (!cap) { char *e = getenv("B"); cap = e ? atol(e) : 1000; tops = maxn; atexit(report); }
    N = n; cnt = 0;
    for (int v = 0; v < n; v++) { o[v] = 0; for (int w = 0; w < n; w++) if (v != w && (g[v] & bit[w])) o[v] |= 1u << w; }
    unsigned full = (1u << n) - 1;
    for (int v = 0; v < n && cnt <= cap; v++) walk(v, full & ~(1u << v));
    if (cnt > cap) return 1;
    if (n == maxn) {
        all_++;
        if (closure(0) == full && closure(1) == full) {
            int ok = 1;
            st_++; if (cnt < mins) mins = cnt;
            for (int v = 0; v < n; v++) { int d = __builtin_popcount(o[v]); if (d < 2 || n - 1 - d < 2) ok = 0; }
            if (ok) { good_++; if (cnt < ming) ming = cnt; }
        }
    }
    return 0;
}
