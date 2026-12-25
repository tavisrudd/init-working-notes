//! Lower bound for the number of laws of the chance of passage of a rule for five voters whose probabilities are independent Beta(2,2).
//! A rule is a mask f of 32 bits: the bit x_1 + 2 x_2 + 4 x_3 + 8 x_4 + 16 x_5 is f(x). F = 2f - 1, extended to [-1,1]^5; on [-1,1] the
//! law Beta(2,2) has the density (3/4)(1 - s^2).
//!
//! f = (g, h) are the two halves at the last coordinate. Since E v^j (1-v)^i = 6 (i+1)! (j+1)! / (r+3)! for i + j = r,
//!     E F^r = 6 / ((r+1)(r+2)(r+3)) * E sum_{i+j=r} (i+1) G^i (j+1) H^j .
//! g runs over the least masks of the 402 classes for four voters, and h over the masks whose class is not before that of g. Up to an
//! exchange in the last coordinate this meets every class. The moments r = 1..9 are computed modulo the prime P by the Gauss rule with
//! 5 nodes for this density in each of four coordinates. The nodes, 0 and the roots of 33 s^4 - 30 s^2 + 5, lie in the field with P
//! elements; the program tests the rule on 1, s, ..., s^9. All denominators are prime to P. A vector of residues is stored as a 64-bit
//! hash. So different stored numbers prove different laws, and a collision could only lower the count.
//! One more law comes from the masks 3ddf928 and 3ddf682: they have the same stored number, and different moments of order 11 modulo P.
//! These are computed with the rule on the nodes 0..11 of [0,1] in each coordinate, whose weights make it exact to degree 11.
//!
//! Replay: rustc -O -C target-cpu=native -o beta_five beta_five.rs && ./beta_five 20      (20 threads, about 250 MB)
use std::sync::{atomic::{AtomicUsize, Ordering}, Mutex};
const P: u64 = 2147482867;
const S15: u64 = 152258183; // square root of 15
const N1: u64 = 680098765; // square root of (15 - 2 sqrt 15)/33
const N2: u64 = 1351284294; // square root of (15 + 2 sqrt 15)/33
const R: usize = 9;

fn pw(mut a: u64, mut e: u64) -> u64 {
    let mut r = 1;
    while e > 0 {
        if e & 1 == 1 { r = r * a % P }
        a = a * a % P;
        e >>= 1
    }
    r
}
fn inv(a: u64) -> u64 { pw(a % P, P - 2) }
fn perms(d: usize) -> Vec<Vec<usize>> {
    if d == 0 { return vec![vec![]] }
    let mut v = vec![];
    for q in perms(d - 1) { for i in 0..d { let mut r = q.clone(); r.insert(i, d - 1); v.push(r) } }
    v
}
fn mix(h: u64, x: u64) -> u64 {
    let mut z = (h ^ x).wrapping_mul(0x9E3779B97F4A7C15);
    z ^= z >> 29;
    z = z.wrapping_mul(0xBF58476D1CE4E5B9);
    z ^ z >> 32
}
/// The moment of order 11 of the extension of f to [0,1]^5 for independent Beta(2,2) coordinates, modulo P.
fn eleventh(f: u32) -> u64 {
    let n = 12usize;
    let moment = |k: u64| 6 * inv((k + 2) * (k + 3)) % P; // E u^k for the density 6 u (1 - u)
    let w: Vec<u64> = (0..n).map(|i| {
        let (mut c, mut den) = (vec![1u64], 1);
        for j in (0..n).filter(|&j| j != i) {
            let mut e = vec![0; c.len() + 1];
            for (k, &x) in c.iter().enumerate() { e[k + 1] = (e[k + 1] + x) % P; e[k] = (e[k] + x * (P - j as u64)) % P }
            c = e;
            den = den * ((P + i as u64 - j as u64) % P) % P
        }
        c.iter().enumerate().map(|(k, &x)| x * moment(k as u64) % P).sum::<u64>() % P * inv(den) % P
    }).collect();
    for k in 0..n as u64 { assert_eq!((0..n).map(|i| w[i] * pw(i as u64, k) % P).sum::<u64>() % P, moment(k)) }
    (0..n.pow(5)).map(|q| {
        let u: Vec<usize> = (0..5).map(|i| q / n.pow(i) % n).collect();
        let value = (0..32).filter(|x| f >> x & 1 == 1)
            .map(|x| (0..5).fold(1, |a, i| a * (if x >> i & 1 == 1 { u[i] as u64 } else { P + 1 - u[i] as u64 }) % P)).sum::<u64>();
        u.iter().fold(pw(value % P, 11), |a, &i| a * w[i] % P)
    }).sum::<u64>() % P
}

fn main() {
    let threads: usize = std::env::args().nth(1).map_or(4, |x| x.parse().unwrap());
    // the Gauss rule for the density (3/4)(1 - s^2), whose moments of orders 0, 2, 4, ... are 3 / ((k+1)(k+3))
    let (a, b) = (N1 * N1 % P, N2 * N2 % P);
    assert!(S15 * S15 % P == 15 && a * 33 % P == (15 + 2 * (P - S15)) % P && b * 33 % P == (15 + 2 * S15) % P);
    let w2 = (3 * inv(70) + (P - a) * inv(10) % P) % P * inv(b * ((b + P - a) % P)) % P;
    let w1 = (inv(10) + (P - w2) * b % P) % P * inv(a) % P;
    let nodes = [0, N1, P - N1, N2, P - N2];
    let weights = [(1 + 2 * (P - w1) + 2 * (P - w2)) % P, w1, w1, w2, w2];
    for k in 0..=R as u64 {
        let e = (0..5).map(|i| weights[i] * pw(nodes[i], k) % P).sum::<u64>() % P;
        assert_eq!(e, if k % 2 == 0 { 3 * inv((k + 1) * (k + 3)) % P } else { 0 });
    }
    // values of F for every mask of four voters at the 625 nodes
    let (nn, nf) = (625usize, 1usize << 16);
    let half = inv(2);
    let mut w = vec![1u64; nn];
    let mut basis = vec![vec![1u64; nn]; 16];
    for q in 0..nn {
        let mut k = q;
        for i in 0..4 {
            let s = nodes[k % 5];
            w[q] = w[q] * weights[k % 5] % P;
            k /= 5;
            for x in 0..16 { basis[x][q] = basis[x][q] * ((if x >> i & 1 == 1 { 1 + s } else { 1 + P - s }) % P * half % P) % P }
        }
    }
    let mut val = vec![(P - 1) as u32; nf * nn];
    for f in 1..nf {
        let (b, g) = (f.trailing_zeros() as usize, f & (f - 1));
        for q in 0..nn { val[f * nn + q] = ((val[g * nn + q] as u64 + 2 * basis[b][q]) % P) as u32 }
    }
    // classes for four voters
    let mut g4 = vec![];
    for p in perms(4) { for r in 0..16usize { g4.push((0..16usize).map(|x| (0..4).map(|i| (x >> p[i] & 1) << i).sum::<usize>() ^ r).collect::<Vec<_>>()) } }
    let (mut class, mut reps) = (vec![usize::MAX; nf], vec![]);
    for f in 0..nf { if class[f] == usize::MAX {
        for m in &g4 { class[(0..16).filter(|&i| f >> m[i] & 1 == 1).map(|i| 1 << i).sum::<usize>()] = reps.len() }
        reps.push(f)
    } }
    assert_eq!(reps.len(), 402);
    let factor: Vec<u64> = (0..=R as u64).map(|r| 6 * inv((r + 1) * (r + 2) * (r + 3)) % P).collect();
    let stored = |g: usize, h: usize| {
        let (gv, hv) = (&val[g * nn..][..nn], &val[h * nn..][..nn]);
        let mut m = [0u64; R];
        for q in 0..nn {
            let (x, y, z) = (gv[q] as u64, hv[q] as u64, w[q]);
            // one = sum_{i+j=r} G^i (j+1) H^j, two = sum_{i+j=r} (i+1) G^i (j+1) H^j
            let (mut one, mut two, mut yr) = (1u64, 1u64, 1u64);
            for (r, a) in m.iter_mut().enumerate() {
                yr = yr * y % P;
                one = (one * x + (r as u64 + 2) * yr) % P;
                two = (two * x + one) % P;
                *a += two * z % P
            }
        }
        (1..=R).fold(1, |k, r| mix(k, m[r - 1] % P * factor[r] % P))
    };
    let (next, out) = (AtomicUsize::new(0), Mutex::new(Vec::new()));
    std::thread::scope(|s| for _ in 0..threads { s.spawn(|| loop {
        let j = next.fetch_add(1, Ordering::Relaxed);
        if j >= reps.len() { break }
        let mut o: Vec<u64> = (0..nf).filter(|&h| class[h] >= j).map(|h| stored(reps[j], h)).collect();
        o.sort_unstable();
        o.dedup();
        out.lock().unwrap().extend(o)
    }); });
    let mut all = out.into_inner().unwrap();
    all.sort_unstable();
    all.dedup();
    println!("Beta(2,2) voters: different vectors of moments 1..{R}: at least {}", all.len());
    let (a, b) = (0x3ddf928u32, 0x3ddf682u32);
    let halves = |f: u32| stored(f as usize & 65535, f as usize >> 16);
    assert!(halves(a) == halves(b) && eleventh(a) != eleventh(b));
    println!("masks {a:x} and {b:x}: same stored number, different moments of order 11");
    println!("at least {} laws", all.len() + 1)
}
