// Scan step lists for vanishing coefficients R_s in odd dimension d = 2q+3, q even (d = 3 mod 4).
// prod_k (1 - u_q(a_k z) Q^{a_k}), u_q(z) = theta_q(-z)/theta_q(z), theta_q the reverse Bessel polynomial. The coefficient of Q^b,
// for b a subset sum with 2b < sum a_k, is R_s up to a nonzero factor, s = sum a_k - 2b. It is evaluated at one point z0 modulo 2^61-1.
// Nonzero modulo p at z0 proves R_s != 0. A zero is printed as a candidate.
// Usage: scan_cancel L M   all lists with 1 <= a_1 <= ... <= a_m <= L, 2 <= m <= M.   For each q also counts zero signed counts.
// Build: rustc -O scan_cancel.rs
const P: u64 = (1 << 61) - 1;
fn mul(a: u64, b: u64) -> u64 {
    let t = a as u128 * b as u128;
    let r = (t & P as u128) as u64 + (t >> 61) as u64;
    if r >= P { r - P } else { r }
}
fn sub(a: u64, b: u64) -> u64 { if a >= b { a - b } else { a + P - b } }
fn add(a: u64, b: u64) -> u64 { let r = a + b; if r >= P { r - P } else { r } }
fn pw(mut a: u64, mut e: u64) -> u64 { let mut r = 1; while e > 0 { if e & 1 == 1 { r = mul(r, a) } a = mul(a, a); e >>= 1 } r }
fn theta(q: u64, z: u64) -> u64 {
    // sum_k (q+k)!/(k!(q-k)! 2^k) z^{q-k}
    let mut c = 1u64; let mut s = 0u64;
    for k in 0..=q {
        s = add(s, mul(c, pw(z, q - k)));
        // c_{k+1}/c_k = (q+k+1)(q-k)/(2(k+1))
        c = mul(mul(c, (q + k + 1) * (q - k) % P), pw(2 * (k + 1), P - 2));
    }
    s
}
const QS: [u64; 6] = [0, 2, 4, 6, 8, 10];
struct S { l: usize, m: usize, u: Vec<[u64; 6]>, lists: u64, coeffs: u64, zeros: [u64; 6], shown: u32, stack: Vec<usize> }
fn rec(s: &mut S, min: usize, cur: &Vec<[u64; 6]>, reach: &Vec<bool>, tot: usize) {
    if s.stack.len() >= 2 {
        s.lists += 1;
        for b in 0..=(tot - 1) / 2 {
            if reach[b] {
                s.coeffs += 1;
                for i in 0..6 {
                    if cur[b][i] == 0 {
                        s.zeros[i] += 1;
                        if i > 0 && s.shown < 40 { s.shown += 1; println!("CANDIDATE q={} d={} steps={:?} s={}", QS[i], 2 * QS[i] + 3, s.stack, tot - 2 * b); }
                    }
                }
            }
        }
    }
    if s.stack.len() == s.m { return; }
    for a in min..=s.l {
        let n = tot + a;
        let mut c = vec![[0u64; 6]; n + 1];
        let mut r = vec![false; n + 1];
        for b in 0..=n {
            if b <= tot { c[b] = cur[b]; r[b] = reach[b]; }
            if b >= a && b - a <= tot {
                for i in 0..6 { c[b][i] = sub(c[b][i], mul(s.u[a][i], cur[b - a][i])); }
                r[b] |= reach[b - a];
            }
        }
        s.stack.push(a);
        rec(s, a, &c, &r, n);
        s.stack.pop();
    }
}
fn main() {
    let v: Vec<usize> = std::env::args().skip(1).map(|x| x.parse().unwrap()).collect();
    let (l, m) = (v[0], v[1]);
    let z0 = 1234567890123456789u64 % P;
    let mut u = vec![[0u64; 6]; l + 1];
    for a in 1..=l { for i in 0..6 {
        let z = mul(a as u64, z0);
        u[a][i] = mul(theta(QS[i], P - z), pw(theta(QS[i], z), P - 2));
    } }
    let mut s = S { l, m, u, lists: 0, coeffs: 0, zeros: [0; 6], shown: 0, stack: vec![] };
    rec(&mut s, 1, &vec![[1; 6]], &vec![true], 0);
    println!("L={} M={} lists={} coefficients={} zeros for q=0,2,4,6,8,10: {:?}", l, m, s.lists, s.coeffs, s.zeros);
}
