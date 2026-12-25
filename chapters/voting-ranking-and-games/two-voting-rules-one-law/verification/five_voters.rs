//! Bounds for the number of laws of the chance of passage of a rule for five voters.
//! A rule is a mask f of 32 bits: the bit x_1 + 2 x_2 + 4 x_3 + 8 x_4 + 16 x_5 is f(x). F = 2f - 1, extended to [-1,1]^5.
//!
//! Lower bound. f = (g, h) are the two halves at the last coordinate, so E F^r = E sum_{i+j=r} G^i H^j / (r+1).
//! g runs over the least masks of the 402 classes for four voters, and h over the masks whose class is not before that of g. Up to an
//! exchange in the last coordinate this meets every class. The moments r = 1..9 are computed modulo the prime P by the Gauss rule
//! with 5 nodes in each of four coordinates, which is exact to degree 9; the nodes lie in the field with P elements, and the
//! program tests the rule on 1, s, ..., s^9. All denominators are prime to P. A vector of residues is stored as a 64-bit hash. So
//! different stored numbers prove different laws, and a collision could only lower the count.
//! One more law comes from the masks 3ddf928 and 3ddf682: they have the same stored number, and different moments of order 11 modulo P.
//! These are computed with the rule on the nodes 0..11 of [0,1] in each coordinate, whose weights make it exact to degree 11.
//!
//! Upper bound. The number of classes comes from Burnside's lemma. Two classes are joined if one of the three identities of the
//! chapter shows that their laws are equal; the canonical form of a mask is the least mask in its orbit (3840 symmetries).
//!
//! Replay: rustc -O -C target-cpu=native -o five_voters five_voters.rs && ./five_voters 20      (20 threads, about 250 MB)
use std::collections::HashMap;
use std::sync::{atomic::{AtomicUsize, Ordering}, Mutex};
const P: u64 = 2147483543;
const S70: u64 = 22757747; // square root of 70
const N1: u64 = 450951835; // square root of (35 - 2 sqrt 70)/63
const N2: u64 = 1034628037; // square root of (35 + 2 sqrt 70)/63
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
fn group(d: usize) -> Vec<Vec<usize>> {
    let mut v = vec![];
    for p in perms(d) { for r in 0..1usize << d {
        v.push((0..1usize << d).map(|x| (0..d).map(|i| (x >> p[i] & 1) << i).sum::<usize>() ^ r).collect())
    } }
    v
}
fn burnside(g: &[Vec<usize>]) -> u64 {
    let mut a = 0u64;
    for m in g {
        let (mut seen, mut c) = (vec![false; m.len()], 0);
        for i in 0..m.len() { if !seen[i] { c += 1; let mut j = i; while !seen[j] { seen[j] = true; j = m[j] } } }
        a += 1 << c
    }
    a / g.len() as u64
}
fn mix(h: u64, x: u64) -> u64 {
    let mut z = (h ^ x).wrapping_mul(0x9E3779B97F4A7C15);
    z ^= z >> 29;
    z = z.wrapping_mul(0xBF58476D1CE4E5B9);
    z ^ z >> 32
}
fn parallel<T: Send, F: Fn(usize) -> T + Sync>(n: usize, threads: usize, f: F) -> Vec<T> {
    let (next, out) = (AtomicUsize::new(0), Mutex::new(Vec::new()));
    std::thread::scope(|s| for _ in 0..threads { s.spawn(|| loop {
        let j = next.fetch_add(1, Ordering::Relaxed);
        if j >= n { break }
        let r = f(j);
        out.lock().unwrap().push((j, r))
    }); });
    let mut o = out.into_inner().unwrap();
    o.sort_by_key(|x| x.0);
    o.into_iter().map(|x| x.1).collect()
}
fn mask(d: usize, h: impl Fn(&[usize]) -> usize) -> u32 {
    (0..1usize << d).map(|x| {
        let u: Vec<usize> = (0..d).map(|i| x >> i & 1).collect();
        let v = h(&u);
        assert!(v < 2);
        (v as u32) << x
    }).sum()
}
/// The moment of order 11 of the extension of f to [0,1]^5 at a uniform point, modulo P.
fn eleventh(f: u32) -> u64 {
    let n = 12usize;
    let w: Vec<u64> = (0..n).map(|i| {
        let (mut c, mut den) = (vec![1u64], 1);
        for j in (0..n).filter(|&j| j != i) {
            let mut e = vec![0; c.len() + 1];
            for (k, &x) in c.iter().enumerate() { e[k + 1] = (e[k + 1] + x) % P; e[k] = (e[k] + x * (P - j as u64)) % P }
            c = e;
            den = den * ((P + i as u64 - j as u64) % P) % P
        }
        c.iter().enumerate().map(|(k, &x)| x * inv(k as u64 + 1) % P).sum::<u64>() % P * inv(den) % P
    }).collect();
    for k in 0..n as u64 { assert_eq!((0..n).map(|i| w[i] * pw(i as u64, k) % P).sum::<u64>() % P, inv(k + 1)) }
    (0..n.pow(5)).map(|q| {
        let u: Vec<usize> = (0..5).map(|i| q / n.pow(i) % n).collect();
        let value = (0..32).filter(|x| f >> x & 1 == 1)
            .map(|x| (0..5).fold(1, |a, i| a * (if x >> i & 1 == 1 { u[i] as u64 } else { P + 1 - u[i] as u64 }) % P)).sum::<u64>();
        u.iter().fold(pw(value % P, 11), |a, &i| a * w[i] % P)
    }).sum::<u64>() % P
}
fn find(p: &mut HashMap<u32, u32>, a: u32) -> u32 {
    let q = *p.entry(a).or_insert(a);
    if q == a { return a }
    let r = find(p, q);
    p.insert(a, r);
    r
}

fn main() {
    let threads: usize = std::env::args().nth(1).map_or(4, |x| x.parse().unwrap());
    // the Gauss rule, for the uniform law on [-1,1]
    assert!(S70 * S70 % P == 70 && N1 * N1 % P * 63 % P == (35 + 2 * (P - S70)) % P && N2 * N2 % P * 63 % P == (35 + 2 * S70) % P);
    let nodes = [0, N1, P - N1, N2, P - N2];
    let (w1, w2) = ((322 + 13 * S70) % P * inv(1800) % P, (322 + 13 * (P - S70)) % P * inv(1800) % P);
    let weights = [64 * inv(225) % P, w1, w1, w2, w2];
    for k in 0..=R as u64 {
        let e = (0..5).map(|i| weights[i] * pw(nodes[i], k) % P).sum::<u64>() % P;
        assert_eq!(e, if k % 2 == 0 { inv(k + 1) } else { 0 });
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
    let g4 = group(4);
    let (mut class, mut reps) = (vec![usize::MAX; nf], vec![]);
    for f in 0..nf { if class[f] == usize::MAX {
        for m in &g4 { class[(0..16).filter(|&i| f >> m[i] & 1 == 1).map(|i| 1 << i).sum::<usize>()] = reps.len() }
        reps.push(f)
    } }
    assert_eq!(reps.len() as u64, burnside(&g4));
    let inverse: Vec<u64> = (0..=R as u64).map(|r| inv(r + 1)).collect();
    // the stored numbers for the moments 1..7 and 1..9 of the rule with halves g and h
    let stored = |g: usize, h: usize| {
        let (gv, hv) = (&val[g * nn..][..nn], &val[h * nn..][..nn]);
        let mut m = [0u64; R];
        for q in 0..nn {
            let (x, y, z) = (gv[q] as u64, hv[q] as u64, w[q]);
            let (mut c, mut yr) = (1u64, 1u64);
            for a in m.iter_mut() { yr = yr * y % P; c = (c * x + yr) % P; *a += c * z % P }
        }
        let mut k = 1;
        for r in 1..=7 { k = mix(k, m[r - 1] % P * inverse[r] % P) }
        let seven = k;
        for r in 8..=R { k = mix(k, m[r - 1] % P * inverse[r] % P) }
        (seven, k)
    };
    let mut all: Vec<(u64, u64)> = parallel(reps.len(), threads, |j| {
        let mut o: Vec<_> = (0..nf).filter(|&h| class[h] >= j).map(|h| stored(reps[j], h)).collect();
        o.sort_unstable();
        o.dedup();
        o
    }).concat();
    all.sort_unstable();
    all.dedup();
    let nine = all.len();
    all.dedup_by_key(|x| x.0);
    println!("different vectors of moments 1..7: at least {}", all.len());
    println!("different vectors of moments 1..{R}: at least {nine}");
    let (a, b) = (0x3ddf928u32, 0x3ddf682u32);
    let halves = |f: u32| stored(f as usize & 65535, f as usize >> 16);
    assert!(halves(a) == halves(b) && eleventh(a) != eleventh(b));
    println!("masks {a:x} and {b:x}: same stored number, different moments of order 11");
    println!("at least {} laws", nine + 1);

    // joins
    let g5 = group(5);
    let classes = burnside(&g5);
    let table: Vec<Vec<[u32; 256]>> = g5.iter().map(|g| g.chunks(8).map(|c| {
        let mut a = [0u32; 256];
        for (b, z) in a.iter_mut().enumerate() { for (i, &y) in c.iter().enumerate() { if b >> i & 1 == 1 { *z |= 1 << y } } }
        a
    }).collect()).collect();
    let canon = |f: u32| table.iter().map(|t| (0..4).fold(0, |a, k| a | t[k][(f >> (8 * k) & 255) as usize])).min().unwrap();
    let (la, lb) = ([0, 0, 0, 1, 2, 2, 3, 1], [0, 0, 0, 2, 1, 1, 3, 2]);
    let unions = |l: [usize; 8]| (0..16).map(|w: usize| mask(3, |u| w >> l[u[0] + 2 * u[1] + 4 * u[2]] & 1)).collect::<Vec<u32>>();
    let v = [mask(3, |u| u[1] * u[2] + u[0] * (1 - u[1]) * (1 - u[2])), mask(3, |u| (1 - u[1]) * (1 - u[2]) + u[0] * u[1] * u[2])];
    let u = [mask(3, |u| u[0] * u[1] + (1 - u[0]) * (1 - u[1]) * u[2]), mask(3, |u| u[0] * u[2] + (1 - u[0]) * u[1] * (1 - u[2]))];
    let f = mask(4, |u| u[2] * u[3] + (u[2] ^ u[3]) * (u[0] ^ u[1]));
    let g = mask(4, |u| (1 - u[3]) * (1 - u[0] * u[1]) + u[3] * (1 - u[2]) * (u[0] ^ u[1]));
    let six = |h: [u32; 2]| vec![0, 255, h[0], 255 ^ h[0], h[1], 255 ^ h[1]];
    let four = |t: u32| vec![0, 65535, t, 65535 ^ t];
    let (mut parent, mut sets) = (HashMap::new(), classes);
    println!("classes of rules: {classes}");
    for (name, x, y, bits, slots) in [("swap", unions(la), unions(lb), 8, 4), ("V, W", six(v), six(u), 8, 4), ("F, G", four(f), four(g), 16, 2)] {
        let pairs = parallel(x.len().pow(slots as u32), threads, |mut i| {
            let (mut a, mut b) = (0, 0);
            for s in 0..slots { a |= x[i % x.len()] << (bits * s); b |= y[i % x.len()] << (bits * s); i /= x.len() }
            (canon(a), canon(b))
        });
        let mut joins = 0;
        for (a, b) in pairs {
            let (a, b) = (find(&mut parent, a), find(&mut parent, b));
            if a != b { parent.insert(a, b); joins += 1; sets -= 1 }
        }
        println!("identity {name}: {joins} joins, {sets} sets of classes remain")
    }
    println!("at most {sets} laws")
}
