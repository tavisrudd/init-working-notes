// Complete check for plane graphs with at most M non-terminal vertices.
//
// Every multilinear coefficient of a bilinear form in the boundary-partition weights belongs to a simple plane graph H with the terminals
// on the outer face, after the reductions (isolated, pendant, series, parallel, loop).  Such an H with m inner vertices is a subgraph of a simple
// triangulation of the 4-gon (3-gon) with m inner vertices.  The program generates all those triangulations, up to relabelling, by inserting
// a vertex of degree 3, 4 or 5, and then runs over ALL subgraphs H in which inner vertices have degree >= 3 and terminals degree >= DT, and all
// two-colourings of E(H).  Exact integers.
// Forms with 4 terminals (DT = 2):  N   = [Z^2 (E4 - P01 P23 - P03 P12 + P02 P13)]/(q-2);   N - AB with A = 01|23, B = 03|12.
// Forms with 4 terminals (DT = 0):  M   = Z^2 (P01 P23 - P02 P13),  M' = Z^2 (P03 P12 - P02 P13).
// Form with 3 terminals (DT = 0):   M3  = Z^2 (P12 - P01 P02) and its two rotations.
// Usage: inner_vertices M PART PARTS   (does m = M only; PART of PARTS of the triangulations)
use std::collections::{BTreeSet, HashSet};
type Tri = [usize; 3];
fn srt(mut t: Tri) -> Tri { t.sort(); t }
fn perms(v: Vec<usize>) -> Vec<Vec<usize>> {
    if v.is_empty() { return vec![vec![]] }
    let mut o = vec![];
    for i in 0..v.len() { let mut r = v.clone(); let x = r.remove(i); for mut p in perms(r) { p.insert(0, x); o.push(p) } }
    o
}
fn canon(t: &BTreeSet<Tri>, nt: usize, n: usize, ps: &[Vec<usize>]) -> Vec<Tri> {
    let mut best: Option<Vec<Tri>> = None;
    for r in 0..nt { for f in 0..2 { for p in ps {
        let g = |x: usize| if x < nt { if f == 0 { (x + r) % nt } else { (nt + r - x) % nt } } else { p[x - nt] };
        let mut v: Vec<Tri> = t.iter().map(|a| srt([g(a[0]), g(a[1]), g(a[2])])).collect();
        v.sort();
        if best.as_ref().map_or(true, |b| v < *b) { best = Some(v) }
    } } }
    let _ = n; best.unwrap()
}
fn edges(t: &[Tri]) -> Vec<(usize, usize)> {
    let mut s = BTreeSet::new();
    for a in t { s.insert((a[0], a[1])); s.insert((a[0], a[2])); s.insert((a[1], a[2])); }
    s.into_iter().collect()
}
fn boundary(ts: &[Tri]) -> Vec<(usize, usize)> { // edges in exactly one of the triangles
    let mut c: Vec<((usize, usize), usize)> = vec![];
    for a in ts { for e in [(a[0], a[1]), (a[0], a[2]), (a[1], a[2])] {
        if let Some(x) = c.iter_mut().find(|x| x.0 == e) { x.1 += 1 } else { c.push((e, 1)) }
    } }
    c.into_iter().filter(|x| x.1 == 1).map(|x| x.0).collect()
}
fn grow(t: &[Tri], new: usize) -> Vec<BTreeSet<Tri>> {
    let k = t.len(); let mut sets: Vec<Vec<usize>> = (0..k).map(|i| vec![i]).collect();
    let adj = |a: usize, b: usize| t[a].iter().filter(|x| t[b].contains(x)).count() == 2;
    for i in 0..k { for j in i + 1..k { if adj(i, j) { sets.push(vec![i, j]);
        for l in 0..k { if l != i && l != j && (adj(l, i) || adj(l, j)) { sets.push(vec![i, j, l]) } } } } }
    let mut o = vec![];
    for s in sets {
        let ts: Vec<Tri> = s.iter().map(|&i| t[i]).collect();
        let b = boundary(&ts);
        let vs: BTreeSet<usize> = b.iter().flat_map(|e| [e.0, e.1]).collect();
        if b.len() != s.len() + 2 || vs.len() != b.len() { continue }
        let mut r: BTreeSet<Tri> = t.iter().enumerate().filter(|(i, _)| !s.contains(i)).map(|x| *x.1).collect();
        for e in b { r.insert(srt([e.0, e.1, new])); }
        o.push(r)
    }
    o
}
fn main() {
    let a: Vec<usize> = std::env::args().skip(1).map(|x| x.parse().unwrap()).collect();
    let (mm, part, parts) = (a[0], a[1], a[2]);
    for nt in [4usize, 3] {
        let mut lev: Vec<Vec<Tri>> = if nt == 4 { vec![vec![[0, 1, 2], [0, 2, 3]]] } else { vec![vec![[0, 1, 2]]] };
        for m in 1..=mm {
            let ps = perms((nt..nt + m).collect()); let mut seen = HashSet::new();
            for t in &lev { for g in grow(t, nt + m - 1) { seen.insert(canon(&g, nt, nt + m, &ps)); } }
            lev = seen.into_iter().collect(); lev.sort();
        }
        // completeness: with the terminals labelled there must be 2,5,20,100,570,3542 (4-gon) and 1,1,3,13,68,399 (3-gon) triangulations (Brown)
        let ps = perms((nt..nt + mm).collect()); let mut labelled = 0usize;
        for t in &lev {
            let mut im = HashSet::new();
            for r in 0..nt { for f in 0..2 { let mut best: Option<Vec<Tri>> = None; for p in &ps {
                let g = |x: usize| if x < nt { if f == 0 { (x + r) % nt } else { (nt + r - x) % nt } } else { p[x - nt] };
                let mut v: Vec<Tri> = t.iter().map(|a| srt([g(a[0]), g(a[1]), g(a[2])])).collect(); v.sort();
                if best.as_ref().map_or(true, |b| v < *b) { best = Some(v) }
            } im.insert(best.unwrap()); } }
            labelled += im.len();
        }
        assert_eq!(labelled, if nt == 4 { [2, 5, 20, 100, 570, 3542][mm] } else { [1, 1, 3, 13, 68, 399][mm] });
        let n = nt + mm; let ne = if nt == 4 { 5 + 3 * mm } else { 3 + 3 * mm };
        // stats per form: graphs with nonzero value, graphs with a negative coefficient, not divisible
        let names = if nt == 4 { vec!["N", "N-AB", "M", "M'"] } else { vec!["M3", "M3'", "M3''"] };
        let mut st = vec![[0usize; 3]; names.len()]; let mut visited = 0usize; let mut wit = vec![String::new(); names.len()];
        for (ti, t) in lev.iter().enumerate() {
            if ti % parts != part { continue }
            let e = edges(t); assert_eq!(e.len(), ne);
            let full = 1usize << ne;
            // state of each edge set: terminal labels packed 2 bits each, number of clusters
            let mut code = vec![0u8; full]; let mut kk = vec![0u8; full];
            for s in 0..full {
                let mut p: [u8; 16] = [0; 16]; for i in 0..n { p[i] = i as u8 } let mut k = n;
                for i in 0..ne { if s >> i & 1 == 1 { let (x, y) = (p[e[i].0], p[e[i].1]); if x != y { k -= 1; let (lo, hi) = (x.min(y), x.max(y)); for z in 0..n { if p[z] == hi { p[z] = lo } } } } }
                let mut c = 0u8; for i in 0..nt { c |= p[i] << (2 * i) } // labels are least elements, so < nt on terminals
                code[s] = c; kk[s] = k as u8;
            }
            let lab = |c: usize, i: usize| c >> (2 * i) & 3;
            let mut ids: Vec<u8> = code.clone(); ids.sort(); ids.dedup(); let nc = ids.len();
            let idx: Vec<u8> = code.iter().map(|c| ids.iter().position(|x| x == c).unwrap() as u8).collect();
            let j = |c: u8, x: usize, y: usize| (lab(c as usize, x) == lab(c as usize, y)) as i64;
            let ev = |c: u8| { let mut z = 0; for i in 0..nt { z ^= 1 << lab(c as usize, i) } (z == 0) as i64 };
            let mut tab = vec![[0i64; 5]; nc * nc]; // N numerator, AB, then the forms M (or M3) in all orientations, as relabelling is used above
            for (x, &p) in ids.iter().enumerate() { for (y, &s) in ids.iter().enumerate() {
                tab[x * nc + y] = if nt == 4 { [
                    ev(p) - j(p, 0, 1) * j(s, 2, 3) - j(p, 0, 3) * j(s, 1, 2) + j(p, 0, 2) * j(s, 1, 3),
                    ev(p) * (1 - j(p, 1, 2)) * ev(s) * (1 - j(s, 0, 1)),
                    j(p, 0, 1) * j(s, 2, 3) - j(p, 0, 2) * j(s, 1, 3), j(p, 0, 3) * j(s, 1, 2) - j(p, 0, 2) * j(s, 1, 3), 0] }
                    else { [0, 0, j(p, 1, 2) - j(p, 0, 1) * j(s, 0, 2), j(p, 0, 2) - j(p, 0, 1) * j(s, 1, 2), j(p, 0, 1) - j(p, 0, 2) * j(s, 1, 2)] };
            } }
            let inc: Vec<usize> = (0..n).map(|v| (0..ne).filter(|&i| e[i].0 == v || e[i].1 == v).map(|i| 1 << i).sum()).collect();
            for h in 0..full {
                if (nt..n).any(|v| (h & inc[v]).count_ones() < 3) { continue }
                visited += 1;
                let t2 = nt == 4 && (0..nt).all(|v| (h & inc[v]).count_ones() >= 2);
                let mut p = [[0i64; 28]; 5];
                let mut s = h;
                loop {
                    let r = h ^ s; let w = &tab[idx[s] as usize * nc + idx[r] as usize]; let d = (kk[s] + kk[r]) as usize;
                    p[0][d] += w[0]; p[1][d] += w[1]; p[2][d] += w[2]; p[3][d] += w[3]; p[4][d] += w[4];
                    if s == 0 { break } s = (s - 1) & h;
                }
                let mut rep = |f: usize, q: &[i64]| {
                    if q.iter().any(|&x| x != 0) { st[f][0] += 1 }
                    if q.iter().any(|&x| x < 0) { st[f][1] += 1; if wit[f].is_empty() { wit[f] = format!("{:?} {:?}", (0..ne).filter(|i| h >> i & 1 == 1).map(|i| e[i]).collect::<Vec<_>>(), q) } }
                };
                if nt == 4 {
                    if t2 {
                        let mut q = [0i64; 28]; let mut c = 0;
                        for i in (1..28).rev() { c = p[0][i] + 2 * c; q[i - 1] = c }
                        if p[0][0] + 2 * c != 0 { panic!("not divisible") }
                        rep(0, &q); for i in 0..28 { q[i] -= p[1][i] } rep(1, &q);
                    }
                    rep(2, &p[2]); rep(3, &p[3]);
                } else { rep(0, &p[2]); rep(1, &p[3]); rep(2, &p[4]) }
            }
        }
        println!("terminals {} inner vertices {} triangulations {} (labelled {}; part {} of {}) subgraphs visited {}", nt, mm, lev.len(), labelled, part, parts, visited);
        for (i, x) in names.iter().enumerate() { println!("  {}: nonzero {} with a negative coefficient {} {}", x, st[i][0], st[i][1], wit[i]) }
    }
}
