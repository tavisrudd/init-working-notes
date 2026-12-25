//! Upper bounds for the number of laws of the chance of passage for n = 4 or 5 voters, by exact joins of classes of rules.
//! No moments, no approximation and no arithmetic modulo a prime.
//!
//! A rule is a mask, a class is given by the least mask in its orbit under permutations of the voters and exchanges of yes and no of
//! single voters. Two classes are joined if a statement of the chapter shows that their laws are equal.
//! 1. Time reversal. Input: the output of loop_sets.py. A rule that depends only on the closed loops of the votes in a graph is a union
//!    of the listed first masks, and its partner is the union of the second masks. All unions for all listed graphs are tried.
//! 2. The second hidden swap, the last line of the input, in the same way. Both hold for independent Beta(a,a) voters, for all a > 0.
//! 3. For uniform voters only: the vectors V, W and the pair F, G, as in four_voters.py and five_voters.rs.
//! Rust, because n = 5 needs about ten million canonical forms.
//!
//! Replay: rustc -O -o joins joins.rs && ./joins LOOPSETS 20      (20 threads; n = 5: about ten seconds)
use std::collections::HashMap;
use std::sync::atomic::{AtomicUsize, Ordering};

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
fn mask(d: usize, h: impl Fn(&[usize]) -> usize) -> u32 {
    (0..1usize << d).map(|x| {
        let u: Vec<usize> = (0..d).map(|i| x >> i & 1).collect();
        let v = h(&u);
        assert!(v < 2);
        (v as u32) << x
    }).sum()
}
fn find(p: &mut HashMap<u32, u32>, a: u32) -> u32 {
    let q = *p.entry(a).or_insert(a);
    if q == a { return a }
    let r = find(p, q);
    p.insert(a, r);
    r
}
/// All pairs of different classes among pair(0), ..., pair(n-1).
fn pairs(n: usize, threads: usize, table: &[Vec<[u32; 256]>], pair: impl Fn(usize) -> (u32, u32) + Sync) -> Vec<(u32, u32)> {
    let canon = |f: u32| table.iter().map(|t| t.iter().enumerate().fold(0, |a, (k, t)| a | t[(f >> (8 * k) & 255) as usize])).min().unwrap();
    let next = AtomicUsize::new(0);
    const BLOCK: usize = 1024;
    let mut all: Vec<(u32, u32)> = std::thread::scope(|s| {
        let h: Vec<_> = (0..threads).map(|_| s.spawn(|| {
            let mut o = vec![];
            loop {
                let j = next.fetch_add(BLOCK, Ordering::Relaxed);
                if j >= n { break }
                for i in j..n.min(j + BLOCK) {
                    let (f, g) = pair(i);
                    let (f, g) = (canon(f), canon(g));
                    if f != g { o.push((f.min(g), f.max(g))) }
                }
            }
            o
        })).collect();
        h.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });
    all.sort_unstable();
    all.dedup();
    all
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let text = std::fs::read_to_string(&args[1]).unwrap();
    let threads: usize = args.get(2).map_or(4, |x| x.parse().unwrap());
    let mut lines = text.lines();
    let n: usize = lines.next().unwrap().split(' ').nth(1).unwrap().parse().unwrap();
    assert!(n == 4 || n == 5);
    let g = group(n);
    let table: Vec<Vec<[u32; 256]>> = g.iter().map(|g| g.chunks(8).map(|c| {
        let mut a = [0u32; 256];
        for (b, z) in a.iter_mut().enumerate() { for (i, &y) in c.iter().enumerate() { if b >> i & 1 == 1 { *z |= 1 << y } } }
        a
    }).collect()).collect();
    let mut sets = burnside(&g);
    println!("{n} voters, classes of rules: {sets}");
    let mut parent = HashMap::new();
    let mut join = |name: &str, list: Vec<(u32, u32)>| {
        let before = sets;
        for (f, g) in list {
            let (f, g) = (find(&mut parent, f), find(&mut parent, g));
            if f != g { parent.insert(f, g); sets -= 1 }
        }
        println!("{name}: {} joins, {sets} sets of classes remain", before - sets);
        sets
    };
    let hex = |x: &str| u32::from_str_radix(x, 16).unwrap();
    let mut last = 0;
    for line in lines {
        let w: Vec<&str> = line.split(' ').collect();
        let at: Vec<(u32, u32)> = w[n + 1..].iter().map(|x| { let (u, v) = x.split_once(':').unwrap(); (hex(u), hex(v)) }).collect();
        let list = pairs(1 << at.len(), threads, &table, |z| {
            at.iter().enumerate().filter(|(i, _)| z >> i & 1 == 1).fold((0, 0), |a, (_, c)| (a.0 | c.0, a.1 | c.1))
        });
        let name = if w[0] == "second-swap" { "second hidden swap".into() } else { format!("reversal, arrows to {}", w[..n].join(" ")) };
        last = join(&name, list)
    }
    println!("independent Beta(a,a) voters, every a > 0: at most {last} laws");
    let v = [mask(3, |u| u[1] * u[2] + u[0] * (1 - u[1]) * (1 - u[2])), mask(3, |u| (1 - u[1]) * (1 - u[2]) + u[0] * u[1] * u[2])];
    let u = [mask(3, |u| u[0] * u[1] + (1 - u[0]) * (1 - u[1]) * u[2]), mask(3, |u| u[0] * u[2] + (1 - u[0]) * u[1] * (1 - u[2]))];
    let f = mask(4, |u| u[2] * u[3] + (u[2] ^ u[3]) * (u[0] ^ u[1]));
    let g = mask(4, |u| (1 - u[3]) * (1 - u[0] * u[1]) + u[3] * (1 - u[2]) * (u[0] ^ u[1]));
    let six = |h: [u32; 2]| vec![0, 255, h[0], 255 ^ h[0], h[1], 255 ^ h[1]];
    let four = |t: u32| vec![0, 65535, t, 65535 ^ t];
    for (name, x, y, bits, slots) in [("V, W", six(v), six(u), 8, 1 << (n - 3)), ("F, G", four(f), four(g), 16, 1 << (n - 4))] {
        let list = pairs(x.len().pow(slots as u32), threads, &table, |mut i| {
            let (mut a, mut b) = (0, 0);
            for s in 0..slots { a |= x[i % x.len()] << (bits * s); b |= y[i % x.len()] << (bits * s); i /= x.len() }
            (a, b)
        });
        last = join(&format!("uniform voters, {name}"), list)
    }
    println!("uniform voters: at most {last} laws")
}
