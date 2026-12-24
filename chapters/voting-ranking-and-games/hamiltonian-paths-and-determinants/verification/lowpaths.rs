// Strong tournaments with at most B Hamiltonian paths, up to isomorphism, for each order up to N.
// Growth: a strong tournament with n >= 4 vertices has a vertex whose deletion leaves a strong one, and deleting a vertex does not
// raise the number H of Hamiltonian paths.  So order n comes from order n-1 by adding one vertex.
// Printed for each order: number of types with H <= B; least H; number and least H of those with all in- and
// out-degrees >= 2; and the number with H <= R = sqrt(det(I+2A)).
// Build: rustc -O lowpaths.rs -o lowpaths ; use: ./lowpaths N B ; the recorded output lowpaths.txt is for N = 12, B = 1000.
use std::collections::HashSet;
type T = Vec<u16>; // t[v] = out-neighbours of v
fn paths(a: &T) -> i64 {
    let n = a.len();
    let mut d = vec![0i64; n << n];
    for v in 0..n { d[(1usize << v) * n + v] = 1 }
    let full = (1usize << n) - 1;
    for s in 1..full { for v in 0..n {
        let x = d[s * n + v];
        if x == 0 { continue }
        let mut r = a[v] as usize & !s;
        while r != 0 { let w = r.trailing_zeros() as usize; r &= r - 1; d[(s | 1 << w) * n + w] += x }
    } }
    (0..n).map(|v| d[full * n + v]).sum()
}
// H of t with one new vertex v, whose out-set is m: v is first, or last, or stands between x (beating v) and y (beaten by v).
// one[y], one[n+x] count Hamiltonian paths of t from y, to x; two[x][y] counts pairs of disjoint paths covering t, the first ending at x, the second starting at y.
fn joints(a: &T) -> (Vec<i64>, Vec<i64>) {
    let n = a.len();
    let full = (1usize << n) - 1;
    let (mut e, mut b) = (vec![0i64; n << n], vec![0i64; n << n]);
    for s in 1..=full { for x in 0..n { if s >> x & 1 == 1 {
        let r = s & !(1 << x);
        if r == 0 { e[s * n + x] = 1; b[s * n + x] = 1; continue }
        for y in 0..n { if r >> y & 1 == 1 { if a[y] >> x & 1 == 1 { e[s * n + x] += e[r * n + y] } else { b[s * n + x] += b[r * n + y] } } }
    } } }
    let mut one: Vec<i64> = (0..n).map(|y| b[full * n + y]).collect();
    one.extend((0..n).map(|x| e[full * n + x]));
    let mut two = vec![0i64; n * n];
    for s in 1..full { for x in 0..n { let q = e[s * n + x]; if q != 0 { for y in 0..n { two[x * n + y] += q * b[(full ^ s) * n + y] } } } }
    (one, two)
}
fn insertions(n: usize, one: &[i64], two: &[i64], m: u32) -> i64 {
    let mut h = 0;
    for x in 0..n { if m >> x & 1 == 1 { h += one[x] } else { h += one[n + x]; for y in 0..n { if m >> y & 1 == 1 { h += two[x * n + y] } } } }
    h
}
fn root(a: &T) -> i64 {
    let n = a.len();
    let mut b: Vec<Vec<i128>> = (0..n).map(|i| (0..n).map(|j| if i == j { 1 } else { 2 * (a[i] >> j & 1) as i128 }).collect()).collect();
    let mut p = 1i128;
    for k in 0..n - 1 {
        for i in k + 1..n { for j in k + 1..n { b[i][j] = (b[i][j] * b[k][k] - b[i][k] * b[k][j]) / p } }
        p = b[k][k];
    }
    let d = b[n - 1][n - 1];
    let q = (d as f64).sqrt().round() as i128;
    assert!(q * q == d);
    q as i64
}
fn strong(a: &T) -> bool {
    let n = a.len();
    let mut s: Vec<u32> = a.iter().map(|x| x.count_ones()).collect();
    s.sort();
    let mut t = 0;
    for q in 1..n { t += s[q - 1] as usize; if t == q * (q - 1) / 2 { return false } }
    true
}
// Colour refinement, then branching on the first cell of least size > 1; the least code over all branches is canonical.
fn refine(a: &T, c: &mut Vec<u32>) {
    let n = a.len();
    loop {
        let k0 = c.iter().collect::<HashSet<_>>().len();
        let sig: Vec<(u32, Vec<u32>)> = (0..n).map(|v| {
            let mut o: Vec<u32> = (0..n).filter(|&w| a[v] >> w & 1 == 1).map(|w| c[w]).collect();
            o.sort();
            (c[v], o)
        }).collect();
        let mut u = sig.clone();
        u.sort();
        u.dedup();
        for v in 0..n { c[v] = u.binary_search(&sig[v]).unwrap() as u32 }
        if u.len() == k0 { return }
    }
}
fn canon(a: &T, mut c: Vec<u32>, best: &mut Option<T>) {
    let n = a.len();
    refine(a, &mut c);
    let mut cell: Option<(usize, u32)> = None;
    for k in 0..n as u32 {
        let z = c.iter().filter(|&&x| x == k).count();
        if z > 1 && cell.map_or(true, |q| z < q.0) { cell = Some((z, k)) }
    }
    match cell {
        None => {
            let mut t = vec![0u16; n];
            for v in 0..n { for w in 0..n { if a[v] >> w & 1 == 1 { t[c[v] as usize] |= 1 << c[w] } } }
            if best.as_ref().map_or(true, |b| t < *b) { *best = Some(t) }
        }
        Some((_, k)) => for v in 0..n { if c[v] == k {
            let mut e: Vec<u32> = c.iter().map(|x| 2 * x + 1).collect();
            e[v] -= 1;
            canon(a, e, best)
        } }
    }
}
fn main() {
    let v: Vec<String> = std::env::args().collect();
    let (nn, b): (usize, i64) = (v[1].parse().unwrap(), v[2].parse().unwrap());
    let mut level: Vec<T> = vec![vec![2, 4, 1]];
    for n in 4..=nn {
        let th = 20;
        let sz = (level.len() + th - 1) / th;
        let mut seen: HashSet<T> = HashSet::new();
        let parts: Vec<HashSet<T>> = std::thread::scope(|s| {
            let hs: Vec<_> = level.chunks(sz.max(1)).map(|ch| s.spawn(move || {
                let mut loc = HashSet::new();
                for t in ch { let (one, two) = joints(t); for m in 1u32..(1 << (n - 1)) - 1 {
                    if insertions(n - 1, &one, &two, m) > b { continue }
                    let mut a: T = (0..n - 1).map(|x| t[x] | if m >> x & 1 == 0 { 1 << (n - 1) } else { 0 }).collect();
                    a.push(m as u16);
                    let mut best = None;
                    canon(&a, vec![0; n], &mut best);
                    loc.insert(best.unwrap());
                } }
                loc
            })).collect();
            hs.into_iter().map(|h| h.join().unwrap()).collect()
        });
        for p in parts { seen.extend(p) }
        level = seen.into_iter().collect();
        let (mut mn, mut mn2, mut c2, mut bad) = (i64::MAX, i64::MAX, 0, 0);
        for a in &level {
            assert!(strong(a));
            let h = paths(a); // a second count, independent of the one used for growth
            assert!(h <= b);
            mn = mn.min(h);
            if h <= root(a) { bad += 1 }
            if a.iter().all(|x| { let o = x.count_ones() as usize; o >= 2 && n - 1 - o >= 2 }) { c2 += 1; mn2 = mn2.min(h) }
        }
        let f = |x: i64| if x == i64::MAX { "-".to_string() } else { x.to_string() };
        println!("n {} classes with H<={}: {} least H {}; with all semidegrees >= 2: {} least H {}; with H<=R: {}", n, b, level.len(), f(mn), c2, f(mn2), bad);
        if level.is_empty() { break }
    }
}
