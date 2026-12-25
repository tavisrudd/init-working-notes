//! Census of strongly connected machines f: Y x {0,1} -> Y with |Y| = n, by exact arithmetic modulo the prime 2^61 - 1.
//! usage: census N     all strongly connected machines with n = 2, ..., N states, N <= 6; the counts are for labelled states
//! For each machine: B = {theta in Q^Y : the log-weights theta (input 0), -theta (input 1) are balanced}, that is,
//! have sum 0 on the cycles of the graph of ordered pairs of distinct states.
//! strong    : strongly connected machines
//! sync      : some word sends all states to one state
//! definite  : the graph of pairs has no cycle
//! open      : some positive balanced law makes all states predict differently, that is, the largest congruence of f
//!             on whose classes every theta in B is constant is trivial
//! iidonly   : every balanced law is independent of the state, that is, dim B = 1
//! open_not_sync : must be 0
//! The vectors that span the equations of B have norm below 84, so for n <= 6 all minors are below 2^39 in absolute value and
//! ranks modulo the prime agree with ranks over Q.
const P: i128 = (1 << 61) - 1;
fn inv(a: i128) -> i128 { let (mut b, mut e, mut r) = (a, P - 2, 1); while e > 0 { if e & 1 == 1 { r = r * b % P } b = b * b % P; e >>= 1 } r }
struct Basis { rows: Vec<(usize, Vec<i128>)> }
impl Basis {
    fn reduce(&self, v: &mut Vec<i128>) { for (p, r) in &self.rows { let c = v[*p]; if c != 0 { for i in 0..v.len() { v[i] = (v[i] - c * r[i]).rem_euclid(P) } } } }
    fn add(&mut self, v: &[i64]) { let mut v: Vec<i128> = v.iter().map(|x| (*x as i128).rem_euclid(P)).collect(); self.reduce(&mut v);
        if let Some(p) = v.iter().position(|x| *x != 0) { let c = inv(v[p]); for x in v.iter_mut() { *x = *x * c % P }
            for (_, r) in self.rows.iter_mut() { let c = r[p]; if c != 0 { for i in 0..v.len() { r[i] = (r[i] - c * v[i]).rem_euclid(P) } } }
            self.rows.push((p, v)) } }
}
fn strong(f: &[Vec<usize>; 2], n: usize) -> bool {
    let mut seen = 1u32; let mut st = vec![0]; while let Some(y) = st.pop() { for s in 0..2 { let z = f[s][y]; if seen >> z & 1 == 0 { seen |= 1 << z; st.push(z) } } }
    if seen != (1u32 << n) - 1 { return false }
    let mut seen = 1u32; loop { let old = seen; for y in 0..n { if seen >> f[0][y] & 1 == 1 || seen >> f[1][y] & 1 == 1 { seen |= 1 << y } } if seen == old { break } }
    seen == (1u32 << n) - 1
}
#[derive(Default, Clone, Debug)] struct T { strong: u64, sync: u64, definite: u64, open: u64, iidonly: u64, bad: u64 }
fn analyse(f: &[Vec<usize>; 2], n: usize, t: &mut T) {
    let m = n * n; let to = |q: usize, s: usize| f[s][q / n] * n + f[s][q % n]; let off = |q: usize| q / n != q % n;
    // Tarjan, iterative, on unmerged pairs
    let mut comp = vec![usize::MAX; m]; let mut idx = vec![usize::MAX; m]; let mut low = vec![0; m]; let mut ons = vec![false; m]; let (mut st, mut c, mut k) = (vec![], 0, 0);
    for q0 in 0..m { if !off(q0) || idx[q0] != usize::MAX { continue } let mut cs = vec![(q0, 0)]; idx[q0] = k; low[q0] = k; k += 1; st.push(q0); ons[q0] = true;
        while let Some((q, s)) = cs.pop() { if s < 2 { cs.push((q, s + 1)); let z = to(q, s); if off(z) { if idx[z] == usize::MAX { idx[z] = k; low[z] = k; k += 1; st.push(z); ons[z] = true; cs.push((z, 0)) } else if ons[z] { low[q] = low[q].min(idx[z]) } } }
            else { if low[q] == idx[q] { loop { let z = st.pop().unwrap(); ons[z] = false; comp[z] = c; if z == q { break } } c += 1 } if let Some(&(p, _)) = cs.last() { low[p] = low[p].min(low[q]) } } } }
    let cyc = (0..m).any(|q| off(q) && (0..2).any(|s| { let z = to(q, s); off(z) && comp[z] == comp[q] }));
    // mergeable pairs
    let mut mg = vec![false; m]; for q in 0..m { mg[q] = !off(q) } loop { let mut ch = false; for q in 0..m { if !mg[q] && (mg[to(q, 0)] || mg[to(q, 1)]) { mg[q] = true; ch = true } } if !ch { break } }
    let sync = mg.iter().all(|x| *x);
    let mut b = Basis { rows: vec![] }; let mut pot: Vec<Option<Vec<i64>>> = vec![None; m];
    let step = |v: &Vec<i64>, q: usize, s: usize| { let mut v = v.clone(); let g = if s == 0 { 1 } else { -1 }; v[q / n] += g; v[q % n] -= g; v };
    for q0 in 0..m { if !off(q0) || pot[q0].is_some() || b.rows.len() == n - 1 { continue } 
        if (0..m).any(|z| comp[z] == comp[q0] && pot[z].is_some() && z != q0) { continue }
        pot[q0] = Some(vec![0; n]); let mut qu = vec![q0]; let mut i = 0;
        while i < qu.len() { let q = qu[i]; i += 1; for s in 0..2 { let z = to(q, s); if off(z) && comp[z] == comp[q] { let v = step(pot[q].as_ref().unwrap(), q, s); match &pot[z] { None => { pot[z] = Some(v); qu.push(z) } Some(w) => { let d: Vec<i64> = (0..n).map(|i| v[i] - w[i]).collect(); if d.iter().any(|x| *x != 0) { b.add(&d) } } } } } } }
    let same = |x: usize, y: usize| { let mut v = vec![0i128; n]; v[x] = 1; v[y] = P - 1; b.reduce(&mut v); v.iter().all(|x| *x == 0) };
    let mut cl = vec![0; n]; for y in 0..n { cl[y] = (0..=y).find(|x| *x == y || same(*x, y)).unwrap() }
    loop { let key = |y: usize| (cl[y], cl[f[0][y]], cl[f[1][y]]); let new: Vec<usize> = (0..n).map(|y| (0..=y).find(|x| key(*x) == key(y)).unwrap()).collect(); if new == cl { break } cl = new }
    let open = (0..n).all(|y| cl[y] == y);
    t.strong += 1; t.sync += sync as u64; t.definite += !cyc as u64; t.open += open as u64; t.iidonly += (b.rows.len() == n - 1) as u64; t.bad += (open && !sync) as u64;
}
/// all machines reachable from state 0, numbered in the order of first visit (y,s) lexicographic
fn canon(f: &mut [Vec<usize>; 2], n: usize, pos: usize, mx: usize, go: &mut dyn FnMut(&[Vec<usize>; 2])) {
    if pos == 2 * n { if mx == n - 1 { go(f) } return } let (y, s) = (pos / 2, pos % 2); if y > mx { return }
    for z in 0..=(mx + 1).min(n - 1) { f[s][y] = z; canon(f, n, pos + 1, mx.max(z), go) }
}
fn main() {
    let a: Vec<String> = std::env::args().collect(); let n: usize = a[1].parse().unwrap(); assert!((2..=6).contains(&n));
    for n in 2..=n { let mut t = T::default(); canon(&mut [vec![0; n], vec![0; n]], n, 0, 0, &mut |f| if strong(f, n) { analyse(f, n, &mut t) }); let k: u64 = (1..n as u64).product();
        println!("n={n} labelled: strong {} sync {} definite {} open {} iidonly {} open_not_sync {}", t.strong * k, t.sync * k, t.definite * k, t.open * k, t.iidonly * k, t.bad * k) }
}
