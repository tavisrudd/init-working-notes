// Two triangles of bits: every remaining sign matrix has an exact nonnegative combination of products of two edges.
// y is an 8x8 sign matrix, y(x,x') = z(x,x') chi(x) chi(x'), with chi the parity sign; each row and column of z has four +1 and four -1.
// If 4 - y is a nonnegative combination of the 144 indicators of (edge of the 3-cube) x (edge of the 3-cube), then y has mean at most 4
// under every signed joint law. By the lemma on harmless columns in the chapter only the y with a row and a column that are -1 exactly at
// two opposite strings remain, and up to symmetry these are
//   case A: column 000 is -1 at {000,111}, row 000 is -1 at {000,111};   case B: column 000 as before, row 001 is -1 at {001,110}.
// Symmetry used in the listing: case A: rows 001, 010, 100 sorted; case B: rows 010, 100 sorted.
// For each y a dual simplex method in floating point, started from the last basis, proposes coefficients b >= 0 with G b = 4 - y.
// Function exact: it looks for a denominator D <= 720 such that k = round(D b) is an integer vector with k >= 0 and G k = D (4 - y) in
// all 64 cells, in integer arithmetic. So the result for each y does not depend on floating point: a wrong proposal is a failure.
// Usage: two_triangles THREADS [HEADS [BOUND]].  HEADS limits the run to the first choices of the first three rows.
// Printed: number of y, number for which the simplex method found none, number without an exact solution (both must be 0), and data that
// depend on the order of the work: residual, smallest coefficient, pivots, and how often each denominator occurs.
use std::sync::atomic::{AtomicUsize, Ordering}; use std::sync::Mutex;
const N: usize = 49; const C: usize = 144;
fn chi(x: usize) -> i32 { if x.count_ones() % 2 == 0 { 1 } else { -1 } }
struct Lp { g: Vec<[u8; 4]>, len: Vec<usize>, cost: Vec<f64>, basis: Vec<usize>, inbas: Vec<bool>, inv: Vec<f64>, d: Vec<f64>, x: Vec<f64>, piv: usize, total: usize }
impl Lp {
    fn new() -> Lp {
        let mut ed = vec![]; for i in 0..8usize { for j in i + 1..8 { if (i ^ j).count_ones() == 1 { ed.push((i, j)) } } }
        let (mut g, mut len) = (vec![], vec![]);
        for &(a, b) in &ed { for &(c, d) in &ed { let mut r = [0u8; 4]; let mut k = 0;
            for u in [a, b] { for v in [c, d] { if u < 7 && v < 7 { r[k] = (u * 7 + v) as u8; k += 1 } } } g.push(r); len.push(k) } }
        let mut s = 88172645463325252u64; let mut cost = vec![];
        for _ in 0..C { s ^= s << 13; s ^= s >> 7; s ^= s << 17; cost.push(1.0 + (s % 1000003) as f64 / 1000003.0) }
        // big-M start: artificial unit columns C..C+N
        let mut l = Lp { g, len, cost, basis: (0..N).map(|i| C + i).collect(), inbas: vec![false; C], inv: vec![0.; N * N], d: vec![0.; C], x: vec![0.; N], piv: 0, total: 0 };
        for i in 0..N { l.inv[i * N + i] = 1. } l.start(); l
    }
    fn row(&self, r: usize, j: usize) -> f64 { (0..self.len[j]).map(|k| self.inv[r * N + self.g[j][k] as usize]).sum() }
    fn pivot(&mut self, r: usize, j: usize) {
        let mut col = [0f64; N]; for i in 0..N { col[i] = self.row(i, j) }
        let p = col[r]; let mut pr = [0f64; N]; for k in 0..N { self.inv[r * N + k] /= p; pr[k] = self.inv[r * N + k] }
        for i in 0..N { if i != r && col[i] != 0. { let f = col[i]; let q = &mut self.inv[i * N..i * N + N]; for k in 0..N { q[k] -= f * pr[k] } } }
        if self.basis[r] < C { self.inbas[self.basis[r]] = false } self.basis[r] = j; self.inbas[j] = true; self.piv += 1; self.total += 1;
    }
    fn price(&mut self) { // reduced costs
        let mut u = [0f64; N]; for i in 0..N { let c = if self.basis[i] < C { self.cost[self.basis[i]] } else { 1e4 }; for k in 0..N { u[k] += c * self.inv[i * N + k] } }
        for j in 0..C { self.d[j] = if self.inbas[j] { 0. } else { self.cost[j] - (0..self.len[j]).map(|k| u[self.g[j][k] as usize]).sum::<f64>() } }
    }
    fn start(&mut self) { // primal simplex with rhs = 4 (constant), which is feasible
        loop { self.price(); let mut j = C; let mut best = -1e-9; for k in 0..C { if self.d[k] < best { best = self.d[k]; j = k } } if j == C { break }
            let (mut r, mut t) = (N, f64::MAX); for i in 0..N { let a = self.row(i, j); if a > 1e-9 { let x: f64 = (0..N).map(|k| self.inv[i * N + k] * (4.0 + 1e-3 * ((k * 37 + 11) % 49) as f64)).sum(); if x / a < t { t = x / a; r = i } } }
            assert!(r < N); self.pivot(r, j) }
        assert!(self.basis.iter().all(|&b| b < C)); self.refactor()
    }
    fn refactor(&mut self) {
        let mut a = vec![0f64; N * 2 * N]; for i in 0..N { let j = self.basis[i]; for k in 0..self.len[j] { a[self.g[j][k] as usize * 2 * N + i] = 1. } a[i * 2 * N + N + i] = 1. }
        for c in 0..N { let mut p = c; for r in c..N { if a[r * 2 * N + c].abs() > a[p * 2 * N + c].abs() { p = r } } assert!(a[p * 2 * N + c].abs() > 1e-9);
            for k in 0..2 * N { a.swap(c * 2 * N + k, p * 2 * N + k) } let v = a[c * 2 * N + c]; for k in 0..2 * N { a[c * 2 * N + k] /= v }
            for r in 0..N { if r != c { let f = a[r * 2 * N + c]; if f != 0. { for k in 0..2 * N { a[r * 2 * N + k] -= f * a[c * 2 * N + k] } } } } }
        for i in 0..N { for k in 0..N { self.inv[i * N + k] = a[i * 2 * N + N + k] } } self.piv = 0; self.price()
    }
    fn solve(&mut self, b: &[f64; N]) -> bool {
        let mut it = 0; loop { it += 1; assert!(it < 100000);
            let (mut r, mut m) = (N, -1e-8); for i in 0..N { let x: f64 = (0..N).map(|k| self.inv[i * N + k] * b[k]).sum(); self.x[i] = x; if x < m { m = x; r = i } }
            if r == N { return true }
            let (mut j, mut t) = (C, f64::MAX); let mut rw = [0f64; C];
            for k in 0..C { if !self.inbas[k] { let a = self.row(r, k); rw[k] = a; if a < -1e-8 { let q = self.d[k].max(0.) / -a; if q < t { t = q; j = k } } } }
            if j == C { if self.piv > 0 { self.refactor(); continue } return false }
            let old = self.basis[r]; for k in 0..C { self.d[k] += t * rw[k] } self.d[old] = t; self.d[j] = 0.; self.pivot(r, j);
            if self.piv > 60 { self.refactor() } }
    }
    fn exact(&self, z: &[u8; 8], bound: i64, ed: &[(usize, usize)]) -> i64 { // the least D that works, or 0
        'd: for dd in 1..=720i64 { let mut c = [[0i64; 8]; 8];
            for i in 0..N { let v = self.x[i] * dd as f64; let k = v.round(); if (v - k).abs() > 1e-6 * dd as f64 || k < 0. { continue 'd }
                let j = self.basis[i]; let (a, b) = ed[j / 12]; let (p, q) = ed[j % 12]; for u in [a, b] { for w in [p, q] { c[u][w] += k as i64 } } }
            for u in 0..8 { for w in 0..8 { let y = (if z[u] >> w & 1 == 1 { 1 } else { -1 }) * chi(u) as i64 * chi(w) as i64; if c[u][w] != dd * (bound - y) { continue 'd } } }
            return dd }
        0 }
    fn residual(&self, b: &[f64; N]) -> f64 { let mut r = *b; for i in 0..N { let j = self.basis[i]; for k in 0..self.len[j] { r[self.g[j][k] as usize] -= self.x[i] } } r.iter().fold(0., |m, v| m.max(v.abs())) }
}
fn rows(case: char) -> (Vec<u8>, usize, u8) { // allowed z-rows; the fixed row
    let four: Vec<u8> = (0..=255u8).filter(|m| m.count_ones() == 4).collect(); let (x0, pair) = if case == 'A' { (0usize, [0usize, 7]) } else { (1, [1, 6]) };
    let mut m = 0u8; for v in 0..8 { let y = if pair.contains(&v) { -1 } else { 1 }; if y * chi(v) * chi(x0) == 1 { m |= 1 << v } } (four, x0, m)
}
fn dfs(x: usize, z: &mut [u8; 8], cnt: &mut [u8; 8], case: char, four: &[u8], x0: usize, m0: u8, f: &mut dyn FnMut(&[u8; 8])) {
    if x == 8 { return f(z) }
    let c0 = (if x == 0 || x == 7 { -1 } else { 1 }) * chi(x) == 1; // column 000
    for &m in four { if x == x0 && m != m0 { continue } if (m & 1 == 1) != c0 { continue }
        if case == 'A' { if x == 2 && m < z[1] || x == 4 && m < z[2] { continue } } else if x == 4 && m < z[2] { continue }
        let mut ok = true; for v in 0..8 { let c = cnt[v] + (m >> v & 1); if c > 4 || c + (7 - x as u8) < 4 { ok = false; break } } if !ok { continue }
        for v in 0..8 { cnt[v] += m >> v & 1 } z[x] = m; dfs(x + 1, z, cnt, case, four, x0, m0, f); for v in 0..8 { cnt[v] -= m >> v & 1 } }
}
fn main() {
    let a: Vec<String> = std::env::args().collect(); let threads: usize = a[1].parse().unwrap(); let limit: usize = a.get(2).map_or(usize::MAX, |s| s.parse().unwrap()); let bound: f64 = a.get(3).map_or(4.0, |s| s.parse().unwrap()); println!("bound tested: {bound}");
    for case in ['A', 'B'] {
        let (four, x0, m0) = rows(case); let mut heads = std::collections::BTreeSet::new();
        // heads: first three rows
        for &p in &four { for &q in &four { for &r in &four { let z = [p, q, r]; if (0..3).all(|x| (x != x0 || z[x] == m0) && ((z[x] & 1 == 1) == ((if x == 0 { -1 } else { 1 }) * chi(x) == 1))) && !(case == 'A' && r < q) { heads.insert(z); } } } }
        let heads: Vec<[u8; 3]> = heads.into_iter().collect(); let next = AtomicUsize::new(0); let hist = Mutex::new(std::collections::BTreeMap::new()); let tot = Mutex::new((0usize, 0usize, 0f64, 0f64, 0usize, vec![])); let t0 = std::time::Instant::now();
        std::thread::scope(|s| { for _ in 0..threads { s.spawn(|| {
            let mut lp = Lp::new(); let mut ed = vec![]; for i in 0..8usize { for j in i + 1..8 { if (i ^ j).count_ones() == 1 { ed.push((i, j)) } } } let mut loc = std::collections::BTreeMap::new(); let (mut n, mut bad, mut res, mut low, mut ex) = (0usize, 0usize, 0f64, 0f64, vec![]);
            loop { let h = next.fetch_add(1, Ordering::Relaxed); if h >= heads.len().min(limit) { break }
                let (mut z, mut cnt) = ([0u8; 8], [0u8; 8]); for x in 0..3 { z[x] = heads[h][x]; for v in 0..8 { cnt[v] += z[x] >> v & 1 } } if cnt.iter().any(|&c| c > 4) { continue }
                dfs(3, &mut z, &mut cnt, case, &four, x0, m0, &mut |z| { n += 1; let mut b = [0f64; N];
                    for x in 0..7 { for v in 0..7 { let y = (if z[x] >> v & 1 == 1 { 1 } else { -1 }) * chi(x) * chi(v); b[x * 7 + v] = bound - y as f64 } }
                    if lp.solve(&b) { *loc.entry(lp.exact(z, bound as i64, &ed)).or_insert(0usize) += 1; res = res.max(lp.residual(&b)); low = lp.x.iter().fold(low, |m, &v| m.min(v)) } else { bad += 1; if ex.len() < 3 { ex.push(*z) } } }) }
            for (k, v) in loc { *hist.lock().unwrap().entry(k).or_insert(0usize) += v } let mut t = tot.lock().unwrap(); t.0 += n; t.1 += bad; t.2 = t.2.max(res); t.3 = t.3.min(low); t.4 += lp.total; t.5.extend(ex); }); } });
        let t = tot.into_inner().unwrap(); println!("case {case}: heads {} certificates {} priced above the bound: {} largest residual {:.1e} smallest coefficient {:.1e} pivots {}", heads.len().min(limit), t.0, t.1, t.2, t.3, t.4);
        let h = hist.into_inner().unwrap(); println!("case {case}: without exact solution: {}; exact solutions by denominator: {:?}", h.get(&0).unwrap_or(&0), h);
        for e in t.5.iter().take(5) { println!("  above: {:?}", e) } eprintln!("{:.1}s", t0.elapsed().as_secs_f64());
    }
}
