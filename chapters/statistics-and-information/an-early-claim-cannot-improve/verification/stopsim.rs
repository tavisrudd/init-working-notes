//! Mean miss of the usual one-ended prediction set under stopping rules that know the population (floating point, seeded).
//! D_n = k-th smallest of n uniform numbers, k = floor(a1 (n+1)); a1 = nominal level used, s = sqrt(a1(1-a1)).
//! Rules, first n in [n0, N], else stop at N:  A: #{U_i < a1} <= a1 n - c s sqrt n  (the rule of the theorem on a fixed level);
//!   B: D_n >= a1 + c s/sqrt n;   C: B, but only at sizes n at which k has just gone up.
//! Each figure is a lower bound for the supremum over stopping rules, up to its standard error.
//! Every path has at least 50 n0 points, so the random numbers of a path do not depend on when the rules stop before that.
//! usage: stopsim n0 a1 N reps seed
use std::cmp::Reverse;
use std::collections::BinaryHeap;
struct R(u64);
impl R {
    fn f(&mut self) -> f64 { // splitmix64
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }
}
#[derive(PartialEq, PartialOrd, Clone, Copy)]
struct F(f64);
impl Eq for F {}
impl Ord for F { fn cmp(&self, o: &F) -> std::cmp::Ordering { self.0.total_cmp(&o.0) } }
const C: [f64; 7] = [0.4, 0.55, 0.7, 0.84, 1.0, 1.15, 1.3];
const M: usize = 22; // 0..21 rules, 21 = D_{n0}
const CAP: f64 = 0.5; // larger points are only counted
fn path(r: &mut R, n0: usize, a: f64, nmax: usize) -> [f64; M] {
    let s = (a * (1. - a)).sqrt();
    let (mut lo, mut hi) = (BinaryHeap::<F>::new(), BinaryHeap::<Reverse<F>>::new());
    let (mut cnt, mut left, mut out) = (0usize, 21, [-1f64; M]);
    let mut kold = 0;
    for n in 1..=nmax {
        let u = r.f();
        if u < a { cnt += 1 }
        if u < CAP {
            if lo.peek().map_or(false, |t| u < t.0) { let t = lo.pop().unwrap(); lo.push(F(u)); hi.push(Reverse(t)) } else { hi.push(Reverse(F(u))) }
        }
        let k = (a * (n + 1) as f64 + 1e-9).floor() as usize;
        if n >= n0 { while lo.len() < k { lo.push(hi.pop().expect("cap too small").0) } }
        else { while lo.len() < k { match hi.pop() { Some(t) => lo.push(t.0), None => break } } }
        if n >= n0 {
            let d = lo.peek().unwrap().0;
            if n == n0 { out[21] = d }
            let q = s * (n as f64).sqrt();
            let jump = k > kold;
            for i in 0..7 {
                let b = d >= a + C[i] * q / n as f64;
                for (j, hit) in [(i, cnt as f64 <= a * n as f64 - C[i] * q), (7 + i, b), (14 + i, b && jump)] {
                    if out[j] < 0. && (hit || n == nmax) { out[j] = d; left -= 1 }
                }
            }
            if left == 0 && n >= 50 * n0 { break }
        }
        kold = k;
    }
    out
}
fn main() {
    let v: Vec<f64> = std::env::args().skip(1).map(|x| x.parse().unwrap()).collect();
    let (n0, a, nmax, reps, seed) = (v[0] as usize, v[1], v[2] as usize, v[3] as usize, v[4] as u64);
    let th = 12;
    let hs: Vec<_> = (0..th).map(|t| std::thread::spawn(move || {
        let mut r = R((seed * 1000 + t as u64).wrapping_mul(0xD1342543DE82EF95));
        let mut z = [(0f64, 0f64); M];
        for _ in 0..reps / th { let o = path(&mut r, n0, a, nmax); for i in 0..M { z[i].0 += o[i]; z[i].1 += o[i] * o[i] } }
        z
    })).collect();
    let mut z = [(0f64, 0f64); M];
    for h in hs { let y = h.join().unwrap(); for i in 0..M { z[i].0 += y[i].0; z[i].1 += y[i].1 } }
    let m = (reps / th * th) as f64;
    let g = |i: usize| { let e = z[i].0 / m; (e, ((z[i].1 / m - e * e) / m).sqrt()) };
    let sc = (n0 as f64 / (a * (1. - a))).sqrt();
    println!("n0={n0} nominal level={a} k(n0)/(n0+1)={:.5} N={nmax} paths={m}", (a * (n0 + 1) as f64 + 1e-9).floor() / (n0 + 1) as f64);
    let (e, d) = g(21);
    println!("  D at n0  mean {e:.5} se {d:.5} scaled excess {:.4}", (e - a) * sc);
    for (r, w) in ["A", "B", "C"].iter().enumerate() { for i in 0..7 { let (e, d) = g(7 * r + i); println!("  {w} c={:.2}  mean {e:.5} se {d:.5} scaled excess {:.4}", C[i], (e - a) * sc) } }
}
