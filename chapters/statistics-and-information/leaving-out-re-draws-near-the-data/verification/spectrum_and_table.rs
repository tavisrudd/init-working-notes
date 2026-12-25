// Independent evaluation of the table for derangements. No crates. Build and run: sh spectrum_and_table.sh
// A. All eigenvalues of the derangement graph for n = 4..24, exact integers, from character sums:
//    sum over derangements s of chi_mu(s) = sum_j (-1)^(n-j) n!/(n-j)! f(mu/(j)), f = number of standard skew tableaux.
//    Tests the bounds for the spectrum and the degrees for n = 14..24, and Renteln's least eigenvalue for n = 4..24.
// B. The table for derangements: both columns in interval arithmetic with outward rounding (only +,-,*,/ and next_up/next_down).
// C. Balanced relabellings: Johnson-scheme sums against the closed formula, exact, m <= 40; then the upper bounds in intervals.
// D. The statistic of the lower column, run in full on S_7 and S_8 against all derangements, the identity counted.
// E. Fresh draws: a line L with b <= L on [0,1] and L(alpha) = the stated bound, checked cell by cell in intervals.
use std::collections::{BTreeMap, HashMap};
#[derive(Clone, Copy)]
struct I(f64, f64);
fn o(a: f64, b: f64) -> I { I(a.next_down(), b.next_up()) }
impl std::ops::Add for I { type Output = I; fn add(self, r: I) -> I { o(self.0 + r.0, self.1 + r.1) } }
impl std::ops::Sub for I { type Output = I; fn sub(self, r: I) -> I { o(self.0 - r.1, self.1 - r.0) } }
impl std::ops::Mul for I { type Output = I; fn mul(self, r: I) -> I {
    let p = [self.0 * r.0, self.0 * r.1, self.1 * r.0, self.1 * r.1];
    o(p.iter().cloned().fold(f64::MAX, f64::min), p.iter().cloned().fold(f64::MIN, f64::max)) } }
impl std::ops::Div for I { type Output = I; fn div(self, r: I) -> I { assert!(r.0 > 0.); 
    let p = [self.0 / r.0, self.0 / r.1, self.1 / r.0, self.1 / r.1];
    o(p.iter().cloned().fold(f64::MAX, f64::min), p.iter().cloned().fold(f64::MIN, f64::max)) } }
fn n(x: f64) -> I { I(x, x) } // exact for integers
fn fr(a: f64, b: f64) -> I { n(a) / n(b) }

fn der(k: usize) -> i128 { let (mut a, mut b) = (1i128, 0i128); for i in 2..=k { let c = (i as i128 - 1) * (a + b); a = b; b = c; } if k == 0 { 1 } else { b } }
fn part_a() {
    let mut lev: BTreeMap<Vec<usize>, Vec<i128>> = BTreeMap::new();
    lev.insert(vec![], vec![1]);
    for nn in 1..=24usize {
        let mut next: BTreeMap<Vec<usize>, Vec<i128>> = BTreeMap::new();
        for (mu, v) in &lev { for i in 0..=mu.len() {
            if i == 0 || i == mu.len() || mu[i - 1] > mu[i] {
                if i == mu.len() && i > 0 && mu[i - 1] < 1 { continue; }
                let mut la = mu.clone(); if i == mu.len() { la.push(1) } else { la[i] += 1 }
                let e = next.entry(la).or_insert(vec![0; nn + 1]); for j in 0..nn { e[j] += v[j]; }
            } } }
        next.get_mut(&vec![nn]).unwrap()[nn] = 1; lev = next;
        if nn < 4 { continue; }
        let d = der(nn); let (mut es, mut md) = (HashMap::new(), i128::MAX); let mut tr = 0f64;
        for (la, v) in &lev {
            let (mut c, mut s) = (1i128, 0i128); // c = n!/(n-j)!
            for j in 0..=nn { let t = c.checked_mul(v[j]).unwrap(); s = if (nn - j) % 2 == 0 { s.checked_add(t) } else { s.checked_sub(t) }.unwrap(); if j < nn { c *= (nn - j) as i128 } }
            assert!(s % v[0] == 0); let e = s / v[0]; es.insert(la.clone(), e); tr += (v[0] as f64 * e as f64 / d as f64).powi(2);
            if nn - la[0] >= 3 && nn - la.len() >= 3 { md = md.min(v[0]); }
        }
        assert!(es[&vec![nn]] == d);
        let ni = nn as i128; let least = *es.values().min().unwrap(); assert!(least * (ni - 1) == -d && es[&vec![nn - 1, 1]] == least);
        let top = *es.iter().filter(|(l, _)| l.len() > 1).map(|(_, e)| e).max().unwrap();
        let rho = es[&vec![nn - 2, 2]].max(es[&vec![nn - 2, 1, 1]]);
        let a2 = ni * (ni - 1) / 2 * der(nn - 2); // sum of the number of 2-cycles
        assert!(es[&vec![nn - 2, 2]] * ni * (ni - 3) == 2 * a2 && es[&vec![nn - 2, 1, 1]] * (ni - 1) * (ni - 2) == 2 * (d - a2));
        let p = ni * (ni - 1) * (ni - 5) / 6;
        println!("n={nn} partitions {} trace K^2 {:.6} least -D/(n-1) ok; top = rho_n: {}; n^2*top/D {:.4}; least deep degree >= p(n): {}", lev.len(), tr, top == rho, (ni * ni) as f64 * top as f64 / d as f64, md >= p);
        if nn >= 14 { assert!(top == rho && md >= p); }
    }
}
// two-sided spectral bound at x in the interval [x, x+pad], and the bound (2q+lo)/(1+lo); upper ends
fn cut(x: f64, pad: f64, q: I, lo: I, hi: I) -> f64 {
    if x + pad >= 1. { return 1.; }
    // x must be a multiple of 1/N: for coarse grids (pad = 1/N) take that multiple, for fine ones the interval contains one
    let x = if pad > 1e-9 { let nn = (1. / pad).round(); fr((x * nn).ceil(), nn) } else { I(x, (x + pad).next_up()) }; let h = n(0.5); let u = x - q + h * (lo - hi) * x; if u.0 <= 0. { return 1.; }
    let r = h * (lo + hi); let v = r * r * x * (n(1.) - x); let u2 = u * u;
    // v/(u^2+v) = 1/(1+u^2/v)
    if v.0 <= 0. { return 1.; }
    (x + n(1.) / (n(1.) + u2 / v)).1.min(1.)
}
fn best(pad: f64, q: I, lo: I, hi: I) -> (f64, f64) {
    let mut b = ((((n(2.) * q) + lo) / (n(1.) + lo)).1.min(1.), -1.);
    let (mut a, mut w) = (q.1, 1. - q.1);
    for round in 0..4 { let mut bx = a; let mut bv = 2.; for i in 1..200 { let x = a + w * i as f64 / 200.; let c = cut(x, pad, q, lo, hi); if c < bv { bv = c; bx = x } }
        if bv < b.0 { b = (bv, bx) } let _ = round; a = (bx - w / 100.).max(q.1); w = (w / 50.).min(1. - a); }
    b
}
fn fresh(claim: f64, al: I, pad: f64, lo: I, hi: I) -> bool {
    let a = al.0; let e = 1e-3; let s = (best(pad, n(a + e), lo, hi).0 - best(pad, n(a - e), lo, hi).0) / (2. * e);
    // b is increasing and L is increasing: on a cell [q0,q1] it is enough that b(q1) <= L(q0); cells are halved where needed
    fn cell(q0: f64, q1: f64, dep: u32, f: &dyn Fn(f64, f64) -> bool) -> bool { f(q0, q1) || (dep > 0 && { let m = (q0 + q1) / 2.; cell(q0, m, dep - 1, f) && cell(m, q1, dep - 1, f) }) }
    let f = |q0: f64, q1: f64| { let l = (n(claim) + n(s) * (n(q0) - al)).0; l >= 1. || best(pad, n(q1), lo, hi).0 <= l };
    for i in 0..1024 { if !cell(i as f64 / 1024., (i + 1) as f64 / 1024., 16, &f) { return false } }
    true
}
fn main() {
    part_a();
    let al = [(1., 100.), (5., 100.), (10., 100.)];
    let claim_lo = [[5.00, 9.49, 14.24], [3.33, 7.24, 12.88], [2.00, 6.53, 11.75], [1.97, 5.93, 10.88], [1.49, 5.47, 10.44]];
    let claim_hi = [[6.90, 12.38, 18.30], [5.11, 10.32, 16.09], [3.63, 8.59, 14.19], [2.49, 7.16, 12.56], [1.87, 6.32, 11.59]];
    for (r, &nn) in [20., 30., 50., 100., 200.].iter().enumerate() { for c in 0..3 {
        let a = fr(al[c].0, al[c].1);
        // e_n = 1/2 up to 1/(n D_{n-2}) < 1e-16; 1/D_n in (0, 2e-18)
        let en = I(0.5 - 1e-16, 0.5 + 1e-16); let lo = fr(1., nn - 1.);
        let h1 = n(2.) * en / n(nn * (nn - 3.)); let h2 = n(2.) * (n(1.) - en) / n((nn - 1.) * (nn - 2.)); let hi = I(h1.0.max(h2.0), h1.1.max(h2.1));
        let (u, x) = best(1e-18, a, lo, hi);
        // k = floor(alpha (D+1)) lies in (alpha D - 1, alpha D + 1]
        let i = I(0., 2e-18); let mut b = (I(0., 0.), 0);
        for j in 1..=nn as usize { let q = (a + I(-1., 1.) * i) / (i + fr(j as f64 - 1., nn - 1.) + if j == 1 { n(1e-300) } else { n(0.) });
            let q = I(q.0.min(1.), q.1.min(1.)); let v = fr(j as f64, nn) * q; if v.0 > b.0 .0 { b = (v, j) } }
        let (cl, ch) = (claim_lo[r][c], claim_hi[r][c]);
        println!("derangements n={nn} level {}%: lower [{:.6},{:.6}] at J={}  upper {:.6} at x={:.5}  stated {cl} to {ch}: {} {}  fresh draws, any d: {}", al[c].0, 100. * b.0 .0, 100. * b.0 .1, b.1, 100. * u, x,
            b.0 .1 * 100. > cl - 1e-9, if x < 0. { "exact, 1/n+2a(1-1/n)".to_string() } else { (100. * u <= ch).to_string() }, x < 0. || fresh(ch / 100., a, 1e-18, lo, hi));
    } }
    // C
    fn bin(a: i128, b: i128) -> i128 { if b < 0 || b > a { return 0 } let mut r = 1; for i in 0..b.min(a - b) { r = r * (a - i) / (i + 1) } r }
    for m in (2..=40i128).step_by(2) { let a = m / 2; for j in 1..=m {
        let s: i128 = (0..=j).map(|t| (if t % 2 == 0 { 1 } else { -1 }) * bin(j, t) * bin(m - j, a - t).pow(2)).sum(); // eigenvalue times binom(m,a)^2
        if j % 2 == 1 { assert!(s == 0) } else { let i = j / 2; assert!(s * bin(m, i) == (if i % 2 == 0 { 1 } else { -1 }) * bin(j, i) * bin(m - j, a - i) * bin(m, a)) } } }
    println!("balanced relabellings: closed formula = Johnson scheme sums, m = 2..40 even");
    let cb = [[7.16, 13.48, 19.50], [4.41, 9.52, 15.22], [2.52, 7.21, 12.62], [1.88, 6.34, 11.61], [1.53, 5.82, 11.00]];
    for (r, &m) in [10., 20., 50., 100., 200.].iter().enumerate() {
        let lo = fr(1., 2. * (m - 1.)); let a = m / 2.;
        // lambda_4 = 6 [a(a-1)]^2 / (m(m-1)(m-2)(m-3)) / binom(m,2); |lambda_{2i+2}/lambda_{2i}| = (2i+1)(a-i)/((m-2i-1)(m-i)) by the formula
        let hi = n(6. * (a * (a - 1.)).powi(2)) / n(m * (m - 1.) * (m - 2.) * (m - 3.)) / n(m * (m - 1.) / 2.);
        let mut l = vec![0f64; 0]; let mut v = 1f64; for i in 0..(m as usize / 2) { let i = i as f64; v *= -(2. * i + 1.) * (a - i) / ((m - 2. * i - 1.) * (m - i)); l.push(v); }
        assert!((l[0] + lo.0).abs() < 1e-12 && (l[1] - hi.0).abs() < 1e-12); let mx = l.iter().cloned().fold(0., f64::max); let mn = l.iter().cloned().fold(0., f64::min);
        assert!(mn == l[0] && mx == l[1]); println!("  m={m}: least eigenvalue lambda_2 = {:.6}, largest lambda_4 = {:.6}", mn, mx);
        let pad = if m == 10. { 1. / 184756. } else { 1e-10 };
        for c in 0..3 { let q = fr(al[c].0, al[c].1); let (u, x) = best(pad, q, lo, hi); println!("  m={m} level {}%: upper {:.6} at x={:.5} stated {}: {}", al[c].0, 100. * u, x, cb[r][c], 100. * u <= cb[r][c]); }
    }
    // D
    for nn in [7usize, 8] {
        fn perms(k: usize) -> Vec<Vec<u8>> { if k == 0 { return vec![vec![]] } let mut r = vec![]; for p in perms(k - 1) { for i in 0..k { let mut q = p.clone(); q.insert(i, k as u8 - 1); r.push(q) } } r }
        let ps = perms(nn); let ix: HashMap<Vec<u8>, usize> = ps.iter().cloned().zip(0..).collect();
        let ds: Vec<&Vec<u8>> = ps.iter().filter(|p| p.iter().enumerate().all(|(i, &x)| i as u8 != x)).collect(); let d = ds.len();
        let mut code = vec![u32::MAX; 8usize.pow(nn as u32)]; let en = |p: &[u8]| p.iter().fold(0usize, |a, &x| a * 8 + x as usize); for (p, &i) in &ix { code[en(p)] = i as u32 }
        let mut s = 88172645463325252u64; let hs: Vec<u64> = ps.iter().map(|_| { s ^= s << 13; s ^= s >> 7; s ^= s << 17; (s >> 1) + 1 }).collect();
        for jj in 1..=4usize {
            let t: Vec<u64> = ps.iter().zip(&hs).map(|(p, &h)| if (p[0] as usize) < jj { h } else { 0 }).collect();
            let mut cnt = vec![0usize; d + 2]; // cnt[c]: number of g with c = 1 + #{s : T(gs) >= T(g)}
            for (g, p) in ps.iter().enumerate() { let mut c = 1; for q in &ds { let e = q.iter().fold(0usize, |a, &x| a * 8 + p[x as usize] as usize); if t[code[e] as usize] >= t[g] { c += 1 } } cnt[c] += 1 }
            for a in [0.01, 0.05, 0.1, 0.2] { let k = (a * (d + 1) as f64).floor() as usize; let sz: usize = cnt[..=k].iter().sum();
                let f = jj as f64 / nn as f64 * (k as f64 / (1. + d as f64 * (jj as f64 - 1.) / (nn as f64 - 1.))).min(1.);
                println!("S_{nn} J={jj} level {a}: k={k} of {} size {:.5}, formula (mean over orders) {:.5}", d + 1, sz as f64 / ps.len() as f64, f) }
        }
    }
}
