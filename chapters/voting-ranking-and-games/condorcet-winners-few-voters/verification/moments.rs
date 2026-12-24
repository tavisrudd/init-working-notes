// Certified enclosures of S^(d)_n = E[ prod_{j<=d} sgn X_j ], X_j = sum over n voters (n odd) of the sign x_j, where one voter's
// sign vector has s pluses with probability 1/(d+1), all sets of size s being equally likely (impartial culture, d rivals).
// Integer fixed point: P(state) is stored as a multiple of 2^-SH, rounded down, on sorted tuples of plus-counts.
// Every step loses at most 1 unit per ordered state, so the total loss at step n is at most n (n+1)^d units.
// usage: moments d nmax      output lines: d n lower upper   (integers in units of 2^-SH; first line gives SH)
// build: rustc -O -C target-cpu=native -o moments moments.rs
fn main() {
    let a: Vec<usize> = std::env::args().skip(1).map(|x| x.parse().unwrap()).collect();
    let (d, nmax) = (a[0], a[1]);
    let fact = |k: usize| -> u128 { (1..=k as u128).product() };
    let den = fact(d + 1);
    let sh = 126 - (128 - den.leading_zeros());
    println!("SH {}", sh);
    let mut bin = vec![vec![0usize; d + 2]; nmax + d + 3];
    for i in 0..bin.len() { bin[i][0] = 1; for j in 1..d + 2 { if i > 0 { bin[i][j] = bin[i - 1][j - 1] + bin[i - 1][j]; } } }
    let size = |n: usize| bin[n + d][d]; // sorted tuples with entries 0..=n
    let mut cur: Vec<u128> = vec![1u128 << sh];
    for n in 1..=nmax {
        let mut new = vec![0u128; size(n)];
        let old = size(n - 1);
        let mut x = vec![0usize; d]; // non-decreasing
        let (mut pos, mut neg) = (0u128, 0u128);
        let mut idx = 0usize;
        loop {
            // sum over the number of pluses taken in each block of equal entries
            let mut blocks: Vec<(usize, usize)> = vec![];
            for &v in &x { match blocks.last_mut() { Some(b) if b.0 == v => b.1 += 1, _ => blocks.push((v, 1)) } }
            let mut take = vec![0usize; blocks.len()];
            let mut acc = 0u128;
            loop {
                let (mut i, mut id, mut s, mut mult, mut ok) = (0usize, 0usize, 0usize, 1u128, true);
                for (b, &t) in blocks.iter().zip(&take) {
                    if t > 0 && b.0 == 0 { ok = false; break; }
                    if t < b.1 && b.0 > n - 1 { ok = false; break; }
                    for q in 0..b.1 { let v = if q < t { b.0 - 1 } else { b.0 }; i += 1; id += bin[v + i - 1][i]; }
                    s += t; mult *= bin[b.1][t] as u128;
                }
                if ok { debug_assert!(id < old); acc += mult * fact(s) * fact(d - s) * cur[id]; }
                let mut j = 0;
                while j < take.len() { if take[j] < blocks[j].1 { take[j] += 1; break; } take[j] = 0; j += 1; }
                if j == take.len() { break; }
            }
            let val = acc / den;
            new[idx] = val;
            if n % 2 == 1 {
                let orb = blocks.iter().fold(fact(d), |m, b| m / fact(b.1));
                if x.iter().filter(|&&v| 2 * v < n).count() % 2 == 1 { neg += orb * val } else { pos += orb * val }
            }
            idx += 1;
            // next tuple in colex order, matching the index sum C(x_i + i - 1, i)
            let mut j = 0;
            while j < d && (if j + 1 < d { x[j] == x[j + 1] } else { x[j] == n }) { j += 1; }
            if j == d { break; }
            x[j] += 1; for q in 0..j { x[q] = 0; }
        }
        assert_eq!(idx, size(n));
        cur = new;
        if n % 2 == 1 {
            let e = n as i128 * ((n + 1) as i128).pow(d as u32);
            let v = pos as i128 - neg as i128;
            println!("{} {} {} {}", d, n, v - e, v + e);
        }
    }
}
