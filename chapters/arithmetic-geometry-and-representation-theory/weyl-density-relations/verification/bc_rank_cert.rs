//! Exact deterministic modular rank certificate for W(BC_n)-averaged Weyl densities
//! of spanning reduced root subsystems of BC_n (n = 1..10) and classical reduced
//! root systems B_n, C_n, D_n (n = 1..10), over two independent large primes
//! p1 = 1_000_000_007 and p2 = 1_000_000_009.
//!
//! Mathematical meaning of the certificate:
//! Every generator b_k, c_k, d_{k+1} lies in Z[x_0, ..., x_{2k}] (in particular
//! d_k = (1/2) det(x_{|i-j|} + x_{i+j-2}) has integer coefficients because row 0
//! is divisible by 2). Hence evaluating all M(n) spanning degree-n monomials at
//! deterministic integer points x^(t) in Z^{2n+1} yields an exact integer matrix E_n.
//! Reducing E_n mod p can only drop rank, so rank_{F_p}(E_n) <= rank_Q(Eva_n).
//! Combining this deterministic lower bound on rank_Q(Eva_n) with the algebraic
//! lower bound dim_Q(I_{span,n}) >= d_n (from the exact Z-identities R_6 = 0,
//! g_2 = 0, R_{10} = 0 proved in the chapter) proves
//! unconditionally over Q:
//!   - I_{span,n} = 0 for n = 1..5,
//!   - I_{span,n} = R_6 * S_{n-6} (dim M(n-6) = 1, 2, 6, 13) for n = 6..9,
//!   - dim_Q I_{span,10} = M(4) + 2 = 31 (spanned by R_6 * S_4, g_2, R_{10}).
//!
//! Replay:
//!   rustc -O bc_rank_cert.rs -o "$TMPDIR/bc_rank_cert" && "$TMPDIR/bc_rank_cert" --check

use std::collections::HashMap;
use std::env;

const PRIMES: [u64; 2] = [1_000_000_007, 1_000_000_009];

fn mod_pow(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1u64;
    a %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = (r * a) % p;
        }
        a = (a * a) % p;
        e >>= 1;
    }
    r
}

fn det_mod(mut a: Vec<Vec<u64>>, p: u64) -> u64 {
    let n = a.len();
    let mut det = 1u64;
    for i in 0..n {
        let mut piv = None;
        for r in i..n {
            if a[r][i] != 0 {
                piv = Some(r);
                break;
            }
        }
        let piv = match piv {
            Some(r) => r,
            None => return 0,
        };
        if piv != i {
            a.swap(i, piv);
            det = (p - det) % p;
        }
        let val = a[i][i];
        det = (det * val) % p;
        let inv = mod_pow(val, p - 2, p);
        for r in (i + 1)..n {
            if a[r][i] != 0 {
                let f = (a[r][i] * inv) % p;
                for c in (i + 1)..n {
                    let sub = (f * a[i][c]) % p;
                    a[r][c] = if a[r][c] >= sub {
                        a[r][c] - sub
                    } else {
                        a[r][c] + p - sub
                    };
                }
            }
        }
    }
    det
}

fn eval_bcd(x: &[u64], nmax: usize, p: u64) -> (Vec<u64>, Vec<u64>, Vec<u64>) {
    let mut b = vec![1u64; nmax + 1];
    let mut c = vec![1u64; nmax + 1];
    let mut d = vec![1u64; nmax + 1];
    d[1] = x[0] % p;
    let inv2 = (p + 1) / 2;
    for n in 1..=nmax {
        let mut bm = vec![vec![0u64; n]; n];
        let mut cm = vec![vec![0u64; n]; n];
        for i in 0..n {
            for j in 0..n {
                let diff = if i >= j { i - j } else { j - i };
                bm[i][j] = (x[diff] + p - x[i + j + 1]) % p;
                cm[i][j] = (x[diff] + p - x[i + j + 2]) % p;
            }
        }
        b[n] = det_mod(bm, p);
        c[n] = det_mod(cm, p);
        if n >= 2 {
            let mut dm = vec![vec![0u64; n]; n];
            for i in 0..n {
                for j in 0..n {
                    let diff = if i >= j { i - j } else { j - i };
                    dm[i][j] = (x[diff] + x[i + j]) % p;
                }
            }
            d[n] = (det_mod(dm, p) * inv2) % p;
        }
    }
    (b, c, d)
}

/// Generate all spanning reduced root subsystems of family:
/// family = "BC" (B_k, C_k, D_k), "B" (B_k, D_k), "C" (C_k, D_k), "D" (D_k).
fn gen_specs(n: usize, family: &str) -> Vec<Vec<(u8, usize)>> {
    let mut items = Vec::new();
    for k in 1..=n {
        if family == "BC" || family == "B" {
            items.push((0u8, k));
        }
        if family == "BC" || family == "C" {
            items.push((1u8, k));
        }
        if k >= 2 {
            items.push((2u8, k));
        }
    }
    let mut specs = Vec::new();
    let mut cur = Vec::new();
    fn bt(
        rem: usize,
        idx: usize,
        items: &[(u8, usize)],
        cur: &mut Vec<(u8, usize)>,
        specs: &mut Vec<Vec<(u8, usize)>>,
    ) {
        if rem == 0 {
            specs.push(cur.clone());
            return;
        }
        for i in idx..items.len() {
            if items[i].1 <= rem {
                cur.push(items[i]);
                bt(rem - items[i].1, i, items, cur, specs);
                cur.pop();
            }
        }
    }
    bt(n, 0, &items, &mut cur, &mut specs);
    specs
}

fn eval_spec(spec: &[(u8, usize)], b: &[u64], c: &[u64], d: &[u64], p: u64) -> u64 {
    let mut v = 1u64;
    for &(kind, k) in spec {
        let f = match kind {
            0 => b[k],
            1 => c[k],
            _ => d[k],
        };
        v = (v * f) % p;
    }
    v
}

/// Exact rank of a collection of row vectors over F_p.
fn row_rank_mod(rows: Vec<Vec<u64>>, m: usize, p: u64) -> usize {
    let mut piv_rows: Vec<(usize, Vec<u64>)> = Vec::new();
    for mut row in rows {
        for &(pc, ref pr) in &piv_rows {
            let f = row[pc];
            if f != 0 {
                for j in pc..m {
                    let sub = (f * pr[j]) % p;
                    row[j] = if row[j] >= sub {
                        row[j] - sub
                    } else {
                        row[j] + p - sub
                    };
                }
            }
        }
        if let Some(fc) = row.iter().position(|&v| v != 0) {
            let inv = mod_pow(row[fc], p - 2, p);
            for v in &mut row[fc..m] {
                *v = (*v * inv) % p;
            }
            piv_rows.push((fc, row));
        }
    }
    piv_rows.len()
}

fn make_deterministic_points(num_pts: usize, dim: usize, p: u64) -> Vec<Vec<u64>> {
    // Fixed deterministic LCG seed -> explicit integer evaluation points in [1, p-1].
    let mut seed: u64 = 0x9E37_79B9_7F4A_7C15;
    let mut pts = Vec::with_capacity(num_pts);
    for _ in 0..num_pts {
        let mut x = vec![1u64; dim];
        for i in 1..dim {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            x[i] = 1 + ((seed >> 16) % (p - 1));
        }
        pts.push(x);
    }
    pts
}

fn known_relation_rank(n: usize, specs: &[Vec<(u8, usize)>], p: u64) -> usize {
    if n < 6 {
        return 0;
    }
    let m = specs.len();
    let mut spec_idx: HashMap<Vec<(u8, usize)>, usize> = HashMap::new();
    for (i, s) in specs.iter().enumerate() {
        let mut cs = s.clone();
        cs.sort();
        spec_idx.insert(cs, i);
    }
    let add_vec = |terms: &[(Vec<(u8, usize)>, i64)]| -> Vec<u64> {
        let mut v = vec![0u64; m];
        for (mon, coeff) in terms {
            let mut cm = mon.clone();
            cm.sort();
            let idx = spec_idx[&cm];
            let cv = ((*coeff % (p as i64)) + (p as i64)) as u64 % p;
            v[idx] = (v[idx] + cv) % p;
        }
        v
    };
    let r6_terms: Vec<(Vec<(u8, usize)>, i64)> = vec![
        (vec![(0, 1), (0, 1), (1, 1), (2, 3)], 4),
        (vec![(0, 1), (0, 1), (1, 2), (2, 2)], 4),
        (vec![(0, 1), (1, 1), (0, 2), (0, 2)], 2),
        (vec![(0, 1), (1, 1), (0, 2), (2, 2)], -16),
        (vec![(0, 1), (1, 1), (1, 1), (2, 3)], -1),
        (vec![(0, 1), (1, 1), (1, 2), (2, 2)], -1),
        (vec![(0, 2), (0, 2), (2, 2)], 4),
        (vec![(1, 1), (1, 1), (0, 2), (2, 2)], 4),
    ];
    let g2_terms: Vec<(Vec<(u8, usize)>, i64)> = vec![
        (vec![(0, 3), (0, 3), (1, 2), (2, 2)], 1),
        (vec![(0, 3), (0, 3), (1, 1), (2, 3)], 1),
        (vec![(0, 2), (0, 2), (1, 3), (2, 3)], 1),
        (vec![(0, 2), (0, 2), (1, 2), (2, 4)], 1),
        (vec![(0, 3), (0, 2), (1, 2), (2, 3)], -4),
    ];
    let r10_terms: Vec<(Vec<(u8, usize)>, i64)> = vec![
        (vec![(0, 1), (0, 1), (0, 2), (1, 2), (2, 4)], 4),
        (vec![(0, 1), (0, 1), (0, 2), (1, 3), (2, 3)], 4),
        (vec![(0, 1), (0, 1), (1, 2), (0, 3), (2, 3)], -16),
        (vec![(0, 1), (1, 1), (0, 2), (1, 2), (2, 4)], -1),
        (vec![(0, 1), (1, 1), (0, 2), (0, 3), (0, 3)], -2),
        (vec![(0, 1), (1, 1), (0, 2), (1, 3), (2, 3)], -1),
        (vec![(0, 1), (1, 1), (1, 2), (0, 3), (2, 3)], 4),
        (vec![(0, 1), (1, 1), (2, 2), (0, 3), (0, 3)], 16),
        (vec![(1, 1), (1, 1), (2, 2), (0, 3), (0, 3)], -4),
        (vec![(0, 2), (2, 2), (0, 3), (0, 3)], -4),
    ];
    let mut vecs: Vec<Vec<u64>> = Vec::new();
    if n == 6 {
        vecs.push(add_vec(&r6_terms));
    } else {
        for mult in gen_specs(n - 6, "BC") {
            let mut t = Vec::new();
            for (mon, c) in &r6_terms {
                let mut cm = mon.clone();
                cm.extend_from_slice(&mult);
                t.push((cm, *c));
            }
            vecs.push(add_vec(&t));
        }
    }
    if n == 10 {
        vecs.push(add_vec(&g2_terms));
        vecs.push(add_vec(&r10_terms));
    }
    row_rank_mod(vecs, m, p)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let check_only = args.iter().any(|a| a == "--check");
    let expected_nullity: [usize; 11] = [0, 0, 0, 0, 0, 0, 1, 2, 6, 13, 31];
    let nmax = 10usize;

    let mut bc_ranks: [[usize; 11]; 2] = [[0; 11]; 2];
    for (pi, &p) in PRIMES.iter().enumerate() {
        let max_m = gen_specs(nmax, "BC").len();
        let pts = make_deterministic_points(max_m + 10, 2 * nmax + 1, p);
        let evals: Vec<_> = pts.iter().map(|x| eval_bcd(x, nmax, p)).collect();

        for n in 1..=nmax {
            let specs = gen_specs(n, "BC");
            let m = specs.len();
            let nsamp = m + 5;
            let rows: Vec<Vec<u64>> = (0..nsamp)
                .map(|t| {
                    let (ref b, ref c, ref d) = evals[t];
                    specs.iter().map(|s| eval_spec(s, b, c, d, p)).collect()
                })
                .collect();
            let rk = row_rank_mod(rows, m, p);
            let nullity = m - rk;
            let known_dim = known_relation_rank(n, &specs, p);
            assert_eq!(
                nullity, expected_nullity[n],
                "BC_{} mod {}: unexpected nullity {} != {}",
                n, p, nullity, expected_nullity[n]
            );
            assert_eq!(
                known_dim, expected_nullity[n],
                "BC_{} mod {}: known relation dim {} != {}",
                n, p, known_dim, expected_nullity[n]
            );
            bc_ranks[pi][n] = rk;
        }

        // Also certify zero nullity for classical reduced types B_n, C_n, D_n (n=1..10)
        for fam in ["B", "C", "D"] {
            for n in 1..=nmax {
                if fam == "D" && n < 2 {
                    continue;
                }
                let specs = gen_specs(n, fam);
                let m = specs.len();
                let nsamp = m + 3;
                let rows: Vec<Vec<u64>> = (0..nsamp)
                    .map(|t| {
                        let (ref b, ref c, ref d) = evals[t];
                        specs.iter().map(|s| eval_spec(s, b, c, d, p)).collect()
                    })
                    .collect();
                let rk = row_rank_mod(rows, m, p);
                assert_eq!(
                    rk, m,
                    "Reduced family {}_{} mod {}: rank {} < {}",
                    fam, n, p, rk, m
                );
            }
        }
    }

    for n in 1..=nmax {
        assert_eq!(bc_ranks[0][n], bc_ranks[1][n]);
        let m = gen_specs(n, "BC").len();
        let d_n = expected_nullity[n];
        println!(
            "BC_{:2}: M={:4}, rank={:4} (mod {} & {}), nullity={:2}, known_alg_dim={:2} [EXACT PINCH OVER Q]",
            n, m, bc_ranks[0][n], PRIMES[0], PRIMES[1], d_n, d_n
        );
    }
    println!(
        "Classical reduced B_1..B_10, C_1..C_10, D_2..D_10: FULL RANK (nullity 0) mod {} & {}",
        PRIMES[0], PRIMES[1]
    );
    if check_only {
        println!("RUST CERT CHECK PASSED");
    } else {
        println!("RUST CERT PASSED");
    }
}
