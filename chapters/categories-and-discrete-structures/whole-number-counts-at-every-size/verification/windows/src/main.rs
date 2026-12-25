//! Exact list of all integer sequences k_0=1,k_1,k_2,... that pass the arithmetic on M points for sample size m
//! (Section "Two labels" of the chapter).
//!
//! usage: windows one M_SAMPLE POINTS [certfile]   type (1,m): is there a sequence that passes on POINTS points and
//!                                       is not 1,1,1,...?  (first differences later than index m+1 are impossible,
//!                                       Lemma "First difference", so the branch 1,1,1,... is cut there)
//!        windows all M_SAMPLE POINTS    all types: the number of sequences k_0..k_(POINTS-m) that pass, and the list
//!
//! Method. Passing on M points means that k_l C(M,m+l) = sum_j h_j C(j,l) with h_j >= 0 on the grid j = 0..N, N = M-m.
//! So L(p) := sum_j h_j p(j) >= 0 for every polynomial p that is >= 0 on the grid. We take p = +-prod (d - r) with a set
//! of i distinct roots that consists of pairs r, r+1 and of end points 0, N. Its sign on the grid is evident, and L(p) >= 0
//! is a lower or upper bound for k_i in terms of k_0..k_(i-1). The roots are improved by the dual simplex method; every
//! bound that is used is valid whatever the roots are, so the list is complete. At i = N all h_j >= 0 are checked.
//! All arithmetic is exact (num-bigint). The certificate file has one line "lower roots;upper roots" per node, in the order of
//! the search; check_windows.py checks it with its own arithmetic.
use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, Signed, Zero};
use std::io::Write;

struct S {
    n: usize,
    m: usize,
    one: bool,
    w: Vec<BigInt>, // C(M, m+l)
    fact: Vec<BigInt>,
    warm: Vec<[Option<Vec<i64>>; 2]>,
    nodes: Vec<u64>,
    leaves: Vec<Vec<BigInt>>,
    cert: Option<std::io::BufWriter<std::fs::File>>,
    longest: Vec<BigInt>,
}

fn binom(n: u64, k: u64) -> BigInt {
    if k > n { return BigInt::zero(); }
    let mut r = BigInt::one();
    for i in 0..k { r = r * (n - i) / (i + 1); }
    r
}
/// coefficients of prod(d - r) in the basis C(d,l)
fn expand(roots: &[i64]) -> Vec<BigInt> {
    let mut c = vec![BigInt::one()];
    for &r in roots {
        let mut e = vec![BigInt::zero(); c.len() + 1];
        for (l, x) in c.iter().enumerate() {
            e[l + 1] += x * (l as i64 + 1);
            e[l] += x * (l as i64 - r);
        }
        c = e;
    }
    c
}
/// coefficients of p/(d-r), where p has the root r
fn divide(p: &[BigInt], r: i64) -> Vec<BigInt> {
    let n = p.len() - 1;
    let mut q = vec![BigInt::zero(); n];
    // p[l+1] = (l+1) q[l] + (l+1-r) q[l+1]
    for l in (0..n).rev() {
        let mut t = p[l + 1].clone();
        if l + 1 < n { t -= &q[l + 1] * (l as i64 + 1 - r); }
        q[l] = t / (l as i64 + 1);
    }
    q
}
impl S {
    fn ends(&self, i: usize, up: bool) -> Vec<i64> {
        match (up, i % 2) {
            (false, 0) => vec![],
            (false, _) => vec![0],
            (true, 0) => vec![0, self.n as i64],
            (true, _) => vec![self.n as i64],
        }
    }
    fn start(&self, i: usize, up: bool) -> Vec<i64> {
        let e = self.ends(i, up);
        let np = (i - e.len()) / 2;
        let lo = if e.contains(&0) { 1 } else { 0 };
        let hi = self.n as i64 - if e.contains(&(self.n as i64)) { 1 } else { 0 };
        let room = hi - lo + 1 - 2 * np as i64;
        let mut v: Vec<i64> = vec![];
        for a in 0..np as i64 {
            let s = lo + 2 * a + room * (2 * a + 1) / (2 * np as i64);
            v.push(s);
            v.push(s + 1);
        }
        v
    }
    fn full(&self, i: usize, up: bool, pairs: &[i64]) -> Vec<i64> {
        let mut v = pairs.to_vec();
        v.extend(self.ends(i, up));
        v.sort();
        v
    }
    /// improve the pairs; returns full root list
    fn optimise(&mut self, k: &[BigInt], up: bool) -> Vec<i64> {
        let i = k.len();
        let mut pairs = self.warm[i][up as usize].clone().unwrap_or_else(|| self.start(i, up));
        let mom: Vec<BigInt> = (0..i).map(|l| &k[l] * &self.w[l]).collect();
        for _ in 0..400 {
            let roots = self.full(i, up, &pairs);
            let p = expand(&roots);
            let mut worst = (0f64, 0i64);
            for &r in &pairs {
                let q = divide(&p, r);
                let mut v = BigInt::zero();
                for l in 0..i { v += &q[l] * &mom[l]; }
                let neg = roots.iter().filter(|&&s| s > r).count() % 2 == 1;
                if neg { v = -v; }
                if v.is_negative() {
                    // size: log2|v| - log2 prod|r-s|
                    let a = v.bits() as f64 - roots.iter().filter(|&&s| s != r).map(|&s| ((r - s).abs() as f64).log2()).sum::<f64>();
                    let a = a + 1e4;
                    if a > worst.0 { worst = (a, r); }
                }
            }
            if worst.0 == 0.0 { break; }
            let at = pairs.iter().position(|&x| x == worst.1).unwrap();
            let (partner, dir) = if at % 2 == 0 { (pairs[at + 1], 1) } else { (pairs[at - 1], -1) };
            let mut e = partner + dir;
            while roots.contains(&e) { e += dir; }
            if e < 0 || e > self.n as i64 { break; }
            pairs[at] = e;
            pairs.sort();
        }
        let r = self.full(i, up, &pairs);
        self.warm[i][up as usize] = Some(pairs);
        r
    }
    /// bound for k_i from L(prod) >= 0 (lower) or <= 0 (upper)
    fn bound(&self, k: &[BigInt], roots: &[i64], up: bool) -> BigInt {
        let i = k.len();
        let p = expand(roots);
        let mut s = BigInt::zero();
        for l in 0..i { s += &p[l] * &k[l] * &self.w[l]; }
        let den = &self.fact[i] * &self.w[i];
        // i! w_i k_i + s >= 0  or <= 0
        if up { (-s).div_floor(&den) } else { -(s.div_floor(&den)) }
    }
    fn go(&mut self, k: &mut Vec<BigInt>) {
        let i = k.len();
        if i > self.longest.len() { self.longest = k.clone(); }
        if i == self.n + 1 {
            for j in 0..=self.n {
                let mut h = BigInt::zero();
                for l in j..=self.n {
                    let t = binom(l as u64, j as u64) * &k[l] * &self.w[l];
                    if (l - j) % 2 == 0 { h += t } else { h -= t }
                }
                if h.is_negative() { return; }
            }
            self.leaves.push(k.clone());
            return;
        }
        if self.one && i == self.m + 2 && k.iter().all(|x| x.is_one()) { return; }
        self.nodes[i] += 1;
        let lo = self.optimise(k, false);
        let hi = self.optimise(k, true);
        let (a, b) = (self.bound(k, &lo, false), self.bound(k, &hi, true));
        if let Some(f) = &mut self.cert {
            let s = |v: &Vec<i64>| v.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",");
            writeln!(f, "{};{}", s(&lo), s(&hi)).unwrap();
        }
        let mut v = a;
        while v <= b {
            k.push(v.clone());
            self.go(k);
            k.pop();
            v += 1;
        }
    }
}
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let one = a[1] == "one";
    let m: usize = a[2].parse().unwrap();
    let pts: usize = a[3].parse().unwrap();
    let n = pts - m;
    let mut fact = vec![BigInt::one()];
    for i in 1..=n + 1 { let x = &fact[i - 1] * i; fact.push(x); }
    let mut s = S {
        n, m, one, fact,
        w: (0..=n).map(|l| binom(pts as u64, (m + l) as u64)).collect(),
        warm: vec![[None, None]; n + 2],
        nodes: vec![0; n + 2],
        leaves: vec![],
        cert: a.get(4).map(|f| std::io::BufWriter::new(std::fs::File::create(f).unwrap())),
        longest: vec![],
    };
    let mut k = if one { vec![BigInt::one(), BigInt::one()] } else { vec![BigInt::one()] };
    s.go(&mut k);
    let tot: u64 = s.nodes.iter().sum();
    let show = |v: &Vec<BigInt>, c: usize| v.iter().take(c).map(|x| x.to_string()).collect::<Vec<_>>().join(" ");
    if one {
        println!("m={} points={} nodes={} sequences that pass and are not 1,1,1,...: {}", m, pts, tot, s.leaves.len());
        for l in &s.leaves { println!("  k = {}", show(l, l.len())); }
        if s.leaves.is_empty() { println!("  longest branch has {} entries: {}", s.longest.len(), show(&s.longest, 40)); }
    } else {
        println!("m={} points={} nodes={} sequences that pass: {}", m, pts, tot, s.leaves.len());
        for l in &s.leaves { println!("  k = {}", show(l, m + 3)); }
    }
}
