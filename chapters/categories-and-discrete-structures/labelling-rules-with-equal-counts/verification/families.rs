// A complete list of block families, without the program genbg: families of B different m-subsets of M points, up to
// permutations of the points, such that every set of m+i points contains at most LIMIT_i of them (i = 1..M-m-1; "-" = no
// limit). The conditions pass to subfamilies, so the families are built one block at a time, with one representative of
// each class (own canonical form: colour refinement, then all ways to individualise, least image).
// Check at each step: with L_b = sum of M!/|Aut| over the classes, sum of M!/|Aut| * (number of extensions) = (b+1) L_{b+1}.
// Usage: families m M B LIMIT_1,LIMIT_2,...  [OUT]     OUT: one family per line, blocks as strings of digits.
use std::collections::HashMap;
use std::io::Write;

fn mix(x: u64) -> u64 { let mut z = x.wrapping_add(0x9e3779b97f4a7c15); z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9); z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb); z ^ (z >> 31) }

fn refine(n: usize, fam: &[u16], col: &mut Vec<u64>) {
    for _ in 0..3 {
        let sums: Vec<u64> = fam.iter().map(|b| mix((0..n).filter(|i| b >> i & 1 == 1).fold(0u64, |a, i| a.wrapping_add(mix(col[i]))))).collect();
        let new: Vec<u64> = (0..n).map(|i| mix(col[i] ^ mix(fam.iter().zip(&sums).filter(|(b, _)| *b >> i & 1 == 1).fold(1u64, |a, (_, s)| a.wrapping_add(mix(*s)))))).collect();
        *col = new;
    }
}

fn canon(n: usize, fam: &[u16], col: Vec<u64>, best: &mut Vec<u16>, hits: &mut u64) {
    let mut col = col;
    refine(n, fam, &mut col);
    let mut ord: Vec<usize> = (0..n).collect();
    ord.sort_by_key(|&i| col[i]);
    // first nontrivial cell
    let mut s = 0;
    while s + 1 < n && col[ord[s]] != col[ord[s + 1]] { s += 1; }
    if s + 1 >= n {
        let mut pos = vec![0; n];
        for (p, &i) in ord.iter().enumerate() { pos[i] = p; }
        let mut img: Vec<u16> = fam.iter().map(|b| (0..n).filter(|i| b >> i & 1 == 1).fold(0u16, |a, i| a | 1 << pos[i])).collect();
        img.sort_unstable();
        if best.is_empty() || img < *best { *best = img; *hits = 1; } else if img == *best { *hits += 1; }
        return;
    }
    let c = col[ord[s]];
    for t in s..n { if col[ord[t]] == c { let mut d = col.clone(); d[ord[t]] = mix(c ^ 0x5555); canon(n, fam, d, best, hits); } }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let (m, n, b): (usize, usize, usize) = (a[1].parse().unwrap(), a[2].parse().unwrap(), a[3].parse().unwrap());
    let subsets = |s: usize| -> Vec<u16> { (0u32..1 << n).filter(|x| x.count_ones() as usize == s).map(|x| x as u16).collect() };
    let mut lim: Vec<(u16, usize)> = vec![];
    for (i, l) in a[4].split(',').enumerate() { if l != "-" { for w in subsets(m + i + 1) { lim.push((w, l.parse().unwrap())); } } }
    let all = subsets(m);
    let fact: u64 = (1..=n as u64).product();
    let mut level: HashMap<Vec<u16>, u64> = HashMap::from([(vec![], fact)]);
    for step in 1..=b {
        let mut next: HashMap<Vec<u16>, u64> = HashMap::new();
        let mut mass = 0u64;
        for (fam, aut) in &level {
            let full: Vec<u16> = lim.iter().filter(|(w, l)| fam.iter().filter(|x| **x & !w == 0).count() >= *l).map(|x| x.0).collect();
            for &x in &all {
                if fam.contains(&x) || full.iter().any(|w| x & !w == 0) { continue; }
                mass += fact / aut;
                let mut g = fam.clone(); g.push(x);
                let (mut best, mut hits) = (vec![], 0);
                canon(n, &g, vec![1; n], &mut best, &mut hits);
                next.insert(best, hits);
            }
        }
        let l: u64 = next.values().map(|h| fact / h).sum();
        println!("blocks {} classes {} labelled {} {}", step, next.len(), l, if l * step as u64 == mass { "agree" } else { "DISAGREE" });
        level = next;
    }
    if let Some(f) = a.get(5) {
        let mut v: Vec<_> = level.into_keys().collect(); v.sort();
        let mut o = std::fs::File::create(f).unwrap();
        for fam in v { writeln!(o, "{}", fam.iter().map(|x| (0..n).filter(|i| x >> i & 1 == 1).map(|i| i.to_string()).collect::<String>()).collect::<Vec<_>>().join(" ")).unwrap(); }
    }
}
