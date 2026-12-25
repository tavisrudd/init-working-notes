// Extreme rays of a pointed cone {x in Z^d : r.x >= 0 for all rows r}: double description, exact integers (checked i64).
// Build: rustc -O extreme_rays.rs      Input: "rows d" and the integer rows.   Output: one line per ray, "tight-count : x_1 .. x_d"; stderr has sizes.
// Order of rows: at each step the row that leaves the fewest rays. Adjacency by the combinatorial test on tight sets.
use std::io::*;
type B = [u64; 4];
fn and(a: &B, b: &B) -> B { [a[0] & b[0], a[1] & b[1], a[2] & b[2], a[3] & b[3]] }
fn cnt(a: &B) -> u32 { a.iter().map(|x| x.count_ones()).sum() }
fn sub(a: &B, b: &B) -> bool { (a[0] & !b[0]) | (a[1] & !b[1]) | (a[2] & !b[2]) | (a[3] & !b[3]) == 0 }
fn gcd(a: i64, b: i64) -> i64 { if b == 0 { a.abs() } else { gcd(b, a % b) } }
fn norm(v: &mut Vec<i64>) { let g = v.iter().fold(0, |g, &x| gcd(g, x)); if g > 1 { for x in v.iter_mut() { *x /= g } } }
fn dot(a: &[i64], b: &[i64]) -> i64 { a.iter().zip(b).fold(0i64, |s, (x, y)| s.checked_add(x.checked_mul(*y).unwrap()).unwrap()) }
fn main() {
    let mut s = String::new(); stdin().read_to_string(&mut s).unwrap();
    let a: Vec<i64> = s.split_whitespace().map(|x| x.parse().unwrap()).collect();
    let (m, d) = (a[0] as usize, a[1] as usize); let row = |i: usize| &a[2 + i * d..2 + i * d + d]; assert!(m <= 256 && a.len() == 2 + m * d);
    // basis: greedy independent rows and the inverse matrix, by fraction-free elimination in i128 rationals
    let mut basis: Vec<usize> = vec![]; let mut ech: Vec<(usize, Vec<i128>)> = vec![];
    fn g128(a: i128, b: i128) -> i128 { if b == 0 { a.abs() } else { g128(b, a % b) } }
    fn nrm(v: &mut Vec<i128>) { let g = v.iter().fold(0, |g, &x| g128(g, x)); if g > 1 { for x in v.iter_mut() { *x /= g } } }
    for i in 0..m {
        if basis.len() == d { break }
        let mut v: Vec<i128> = row(i).iter().map(|&x| x as i128).collect(); v.extend(std::iter::repeat(0).take(d)); v[d + basis.len()] = 1;
        for (c, e) in &ech { if v[*c] != 0 { let (p, q) = (e[*c], v[*c]); for k in 0..2 * d { v[k] = v[k] * p - e[k] * q } nrm(&mut v) } }
        if let Some(c) = (0..d).find(|&c| v[c] != 0) {
            for (_, e) in ech.iter_mut() { if e[c] != 0 { let (p, q) = (v[c], e[c]); for k in 0..2 * d { e[k] = e[k] * p - v[k] * q } nrm(e) } }
            ech.push((c, v)); basis.push(i);
        }
    }
    assert!(basis.len() == d, "cone not pointed");
    // ech rows: e[c] x_c = sum_j e[d+j] (r_j.x): ray j has r_j.x > 0, all other basis rows 0
    let mut rays: Vec<(Vec<i64>, B)> = vec![];
    for j in 0..d {
        let l = ech.iter().fold(1i128, |l, (c, e)| l / g128(l, e[*c]) * e[*c].abs());
        let mut x = vec![0i64; d]; for (c, e) in &ech { x[*c] = (l / e[*c] * e[d + j]) as i64 } norm(&mut x);
        let mut z = [0u64; 4]; for (k, &b) in basis.iter().enumerate() { let t = dot(row(b), &x); assert!((t > 0) == (k == j) && t >= 0); if k != j { z[b / 64] |= 1 << (b % 64) } }
        rays.push((x, z));
    }
    let mut left: Vec<usize> = (0..m).filter(|i| !basis.contains(i)).collect(); let mut peak = d;
    while !left.is_empty() {
        let (k, &i) = left.iter().enumerate().min_by_key(|(_, &i)| {
            let (mut p, mut n, mut o) = (0u64, 0u64, 0u64); for (x, _) in &rays { let t = dot(row(i), x); if t > 0 { p += 1 } else if t < 0 { n += 1 } else { o += 1 } } p * n + p + o }).unwrap();
        left.remove(k);
        let val: Vec<i64> = rays.iter().map(|(x, _)| dot(row(i), x)).collect();
        let (pos, neg): (Vec<usize>, Vec<usize>) = ((0..rays.len()).filter(|&j| val[j] > 0).collect(), (0..rays.len()).filter(|&j| val[j] < 0).collect());
        let mut new = vec![]; let bit = |z: &mut B| z[i / 64] |= 1 << (i % 64); let zs: Vec<B> = rays.iter().map(|r| r.1).collect();
        for &p in &pos { for &q in &neg {
            let z = and(&zs[p], &zs[q]); if (cnt(&z) as usize) + 2 < d { continue }
            if zs.iter().enumerate().any(|(j, w)| sub(&z, w) && j != p && j != q) { continue }
            let mut x: Vec<i64> = rays[p].0.iter().zip(&rays[q].0).map(|(a, b)| val[p].checked_mul(*b).unwrap() - val[q].checked_mul(*a).unwrap()).collect();
            norm(&mut x); let mut z = z; bit(&mut z); new.push((x, z));
        } }
        let mut keep = vec![]; for (j, mut r) in rays.into_iter().enumerate() { if val[j] == 0 { bit(&mut r.1) } if val[j] >= 0 { keep.push(r) } }
        keep.extend(new); rays = keep; peak = peak.max(rays.len()); eprintln!("row {} rays {} left {}", i, rays.len(), left.len());
    }
    eprintln!("rays {} peak {}", rays.len(), peak); let o = stdout(); let mut o = BufWriter::new(o.lock());
    for (x, z) in &rays { write!(o, "{} :", cnt(z)).unwrap(); for t in x { write!(o, " {}", t).unwrap() } writeln!(o).unwrap() }
}
