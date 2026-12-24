// The sampler of the theorem on the total cost, a variant with another schedule, and Algorithms 1 and 2 of arXiv:2211.12868.
// Usage: sampler MODE INSTANCE REPS SEED [X]
//   s      the sampler of part (b) of the theorem on the total cost, with the maximum likelihood estimate (uniform if there is none)
//   alg1   Algorithm 1 of the paper, which is the label process

//   b      the variant with stages T = 2,2,4,4,8,8,...; each takes ceil(T) samples, computes the estimate, runs one round with new samples
//   b0     the same with doubling started at T = X (a power of 2); used only to see where the samples go
//   round  one round with p = D times factors e^{+-1/6} and T = 40 phi R log(4n), X = phi*R; repeated until success 
//   bad    rounds with p uniform and fixed T = X, repeated until success: tests exactness for a wrong estimate and many failures
//   alg2   Algorithm 2 with p = D exactly (the best case of Algorithm 3; the samples for learning are not counted), repeated until it accepts
//   alg2t  Algorithm 2 with p = min(1, n D), repeated until it accepts
// Output: mean number of samples per output with standard error, share used for learning, mean number of rounds, chi-square of the output law.
// Pseudorandom numbers: PCG64-DXSM. Vertices with expected count below 10 are pooled for the chi-square.
use std::env; use std::fs;

struct Pcg { s: u128, inc: u128 }
impl Pcg {
    fn new(seed: u64) -> Pcg { let mut g = Pcg { s: 0, inc: ((seed as u128) << 1) | 1 }; g.next(); g.s = g.s.wrapping_add(0x9E3779B97F4A7C15F39CC0605CEDC835u128 ^ (seed as u128)); for _ in 0..8 { g.next(); } g }
    fn next(&mut self) -> u64 {
        const M: u64 = 0xda942042e4dd58b5;
        let mut hi = (self.s >> 64) as u64; let lo = (self.s as u64) | 1;
        self.s = self.s.wrapping_mul(M as u128).wrapping_add(self.inc);
        hi ^= hi >> 32; hi = hi.wrapping_mul(M); hi ^= hi >> 48; hi.wrapping_mul(lo)
    }
    fn u(&mut self) -> f64 { (self.next() >> 11) as f64 * (1.0 / 9007199254740992.0) }
}

struct Inst { n: usize, e: Vec<(usize, usize)>, cum: Vec<f64>, uniform: bool, d: Vec<f64> }
impl Inst {
    fn read(f: &str) -> Inst {
        let t = fs::read_to_string(f).unwrap(); let mut it = t.split_whitespace();
        let n: usize = it.next().unwrap().parse().unwrap(); let m: usize = it.next().unwrap().parse().unwrap();
        let (mut e, mut q) = (vec![], vec![]);
        for _ in 0..m { let a = it.next().unwrap().parse().unwrap(); let b = it.next().unwrap().parse().unwrap(); e.push((a, b)); q.push(it.next().unwrap().parse::<f64>().unwrap()); }
        let mut d: Vec<f64> = (0..n).map(|_| it.next().unwrap().parse().unwrap()).collect();
        let s: f64 = d.iter().sum(); for x in d.iter_mut() { *x /= s; }
        let uniform = q.iter().all(|&x| (x - q[0]).abs() < 1e-15);
        let mut c = 0.0; let cum = q.iter().map(|x| { c += x; c }).collect();
        Inst { n, e, cum, uniform, d }
    }
    // the oracle: index of the pair, and whether its first end won
    fn sample(&self, g: &mut Pcg) -> (usize, bool) {
        let m = self.e.len();
        let k = if self.uniform { ((g.u() * m as f64) as usize).min(m - 1) } else { let u = g.u() * self.cum[m - 1]; self.cum.partition_point(|&c| c <= u).min(m - 1) };
        let (a, b) = self.e[k];
        (k, g.u() * (self.d[a] + self.d[b]) < self.d[a])
    }
}

// maximum likelihood estimate; uniform vector if there is no maximum (Ford's condition: the graph loser -> winner is strongly connected)
fn mle(ins: &Inst, wins: &[[u64; 2]]) -> Vec<f64> {
    let n = ins.n; let unif = vec![1.0 / n as f64; n];
    let (mut f, mut r) = (vec![vec![]; n], vec![vec![]; n]);
    for (k, &(a, b)) in ins.e.iter().enumerate() {
        if wins[k][0] > 0 { f[b].push(a); r[a].push(b); }
        if wins[k][1] > 0 { f[a].push(b); r[b].push(a); }
    }
    for g in [&f, &r] {
        let mut seen = vec![false; n]; seen[0] = true; let mut st = vec![0]; let mut c = 1;
        while let Some(u) = st.pop() { for &v in &g[u] { if !seen[v] { seen[v] = true; c += 1; st.push(v); } } }
        if c < n { return unif; }
    }
    // damped Newton for z with z[n-1] = 0; Cholesky of the Hessian without the last row and column
    let ll = |z: &[f64]| -> f64 { let mut s = 0.0; for (k, &(a, b)) in ins.e.iter().enumerate() { let t = z[a] - z[b];
        s -= wins[k][0] as f64 * (-t).exp().ln_1p() + wins[k][1] as f64 * t.exp().ln_1p(); } s };
    let m = n - 1; let mut z = vec![0.0; n]; let mut cur = ll(&z);
    for _ in 0..500 {
        let mut gr = vec![0.0; n]; let mut h = vec![0.0; n * n];
        for (k, &(a, b)) in ins.e.iter().enumerate() {
            let (w, l) = (wins[k][0] as f64, wins[k][1] as f64); let t = 1.0 / (1.0 + (z[b] - z[a]).exp());
            let s = w - (w + l) * t; gr[a] += s; gr[b] -= s; let c = (w + l) * t * (1.0 - t);
            h[a * n + a] += c; h[b * n + b] += c; h[a * n + b] -= c; h[b * n + a] -= c;
        }
        for j in 0..m { for i in j..m { let mut s = h[i * n + j]; for k in 0..j { s -= h[i * n + k] * h[j * n + k]; } if i == j { h[i * n + i] = s.max(1e-300).sqrt(); } else { h[i * n + j] = s / h[j * n + j]; } } }
        let mut x = gr.clone();
        for i in 0..m { let mut s = x[i]; for k in 0..i { s -= h[i * n + k] * x[k]; } x[i] = s / h[i * n + i]; }
        for i in (0..m).rev() { let mut s = x[i]; for k in i + 1..m { s -= h[k * n + i] * x[k]; } x[i] = s / h[i * n + i]; }
        x[m] = 0.0;
        let big = x.iter().fold(0.0f64, |a, &b| a.max(b.abs()));
        let mut step = 1.0;
        loop { let y: Vec<f64> = (0..n).map(|i| z[i] + step * x[i]).collect(); let v = ll(&y); if v >= cur { z = y; cur = v; break; } step *= 0.5; if step < 1e-6 { break; } }
        if big < 1e-8 || step < 1e-6 { break; } // no gain above rounding: converged
    }
    let mx = z.iter().cloned().fold(f64::MIN, f64::max); let s: f64 = z.iter().map(|x| (x - mx).exp()).sum();
    z.iter().map(|x| (x - mx).exp() / s).collect()
}

const G: u32 = u32::MAX;
// One round. Samples (rate 1) and ground marks (total rate theta) on [0,T] are one Poisson process of rate 1+theta, thinned.
fn round(ins: &Inst, p: &[f64], t_end: f64, theta: f64, st: &mut Vec<Vec<u32>>, g: &mut Pcg) -> (u64, Option<usize>) {
    let n = ins.n; for s in st.iter_mut() { s.clear(); }
    let mut cp = vec![0.0; n]; let mut c = 0.0; for x in 0..n { c += p[x]; cp[x] = c; }
    let (mut t, mut used) = (0.0, 0u64);
    loop {
        t -= (1.0 - g.u()).ln() / (1.0 + theta); if t > t_end { break; }
        if g.u() * (1.0 + theta) < theta { let u = g.u() * c; let x = cp.partition_point(|&v| v <= u).min(n - 1); st[x].push(G); continue; }
        used += 1;
        let (k, first) = ins.sample(g); let (a, b) = ins.e[k]; let win = if first { a } else { b };
        let x = if g.next() >> 63 == 0 { a } else { b };
        let go = if win != x && (p[x] >= p[win] || g.u() * p[win] < p[x]) { win } else { x };
        st[x].push(go as u32);
    }
    let mut pos = vec![0usize; n]; let mut intree = vec![false; n]; let mut next = vec![G; n]; let mut ground = 0; let mut out = 0;
    for s in 0..n {
        let mut x = s;
        while !intree[x] { if pos[x] == st[x].len() { return (used, None); } next[x] = st[x][pos[x]]; pos[x] += 1; if next[x] == G { break; } x = next[x] as usize; }
        x = s;
        while !intree[x] { intree[x] = true; if next[x] == G { ground += 1; out = x; break; } x = next[x] as usize; }
    }
    (used, if ground == 1 { Some(out) } else { None })
}

// Algorithm 2 (with p = 1 it is Algorithm 1): coupling from the past; the map is composed with the new (earlier) sample on the inside
fn cftp(ins: &Inst, p: &[f64], f: &mut Vec<usize>, g: &mut Pcg) -> (u64, Option<usize>) {
    let n = ins.n; let mut used = 0; let mut cnt = vec![1u32; n]; let mut img = n; for x in 0..n { f[x] = x; }
    while img > 1 {
        used += 1; let (k, first) = ins.sample(g); let (a, b) = ins.e[k]; let (w, l) = if first { (a, b) } else { (b, a) };
        if f[w] != f[l] && (p[l] >= p[w] || g.u() * p[w] < p[l]) { cnt[f[l]] -= 1; if cnt[f[l]] == 0 { img -= 1; } f[l] = f[w]; cnt[f[w]] += 1; }
    }
    (used, if g.u() < p[f[0]] { Some(f[0]) } else { None })
}

fn main() {
    let a: Vec<String> = env::args().collect(); let mode = a[1].as_str(); let ins = Inst::read(&a[2]);
    let reps: u64 = a[3].parse().unwrap(); let mut g = Pcg::new(a[4].parse().unwrap()); let xx: f64 = a.get(5).map_or(2.0, |s| s.parse().unwrap());
    let n = ins.n; let l4 = (4.0 * n as f64).ln(); let mut st: Vec<Vec<u32>> = vec![vec![]; n]; let mut f = vec![0; n];
    let (mut cnt, mut s1, mut s2, mut learn, mut rounds) = (vec![0u64; n], 0.0, 0.0, 0u64, 0u64);
    for _ in 0..reps {
        let mut used = 0u64;
        let out = match mode {
            "b" | "b0" => { let mut t = if mode == "b" { 2.0 } else { xx }; let mut second = false;
                loop {
                    let mut w = vec![[0u64; 2]; ins.e.len()]; let m = (t as f64).ceil() as u64;
                    for _ in 0..m { let (k, first) = ins.sample(&mut g); w[k][if first { 0 } else { 1 }] += 1; }
                    let p = mle(&ins, &w); used += m; learn += m; rounds += 1;
                    let (u, o) = round(&ins, &p, t, 2.0 * l4 / t, &mut st, &mut g); used += u;
                    if let Some(x) = o { break x; }
                    if second { t *= 2.0; } second = !second;
                } }
            // the schedule of the theorem: T >= n a power of 2; phase j runs ceil(2^i/(i+1)^2) stages with T = 2^(k0+j-i), i = 0..j; a stage fails above 2T samples
            "s" => { let k0 = (n as f64).log2().ceil() as i32; let mut j = 0;
                'all: loop {
                    for i in 0..=j { let t = 2f64.powi(k0 + j - i); let reps = (2f64.powi(i) / ((i + 1) * (i + 1)) as f64).ceil() as u64;
                        for _ in 0..reps {
                            let mut w = vec![[0u64; 2]; ins.e.len()]; let m = t as u64;
                            for _ in 0..m { let (k, first) = ins.sample(&mut g); w[k][if first { 0 } else { 1 }] += 1; }
                            let p = mle(&ins, &w); used += m; learn += m; rounds += 1;
                            let (u, o) = round(&ins, &p, t, 2.0 * l4 / t, &mut st, &mut g); used += u.min(2 * m);
                            if u <= 2 * m { if let Some(x) = o { break 'all x; } }
                        } }
                    j += 1;
                } }
            "round" | "bad" => { let t = if mode == "round" { 40.0 * xx * l4 } else { xx };
                let mut p: Vec<f64> = if mode == "round" { (0..n).map(|x| ins.d[x] * if x % 3 == 0 { (1.0f64 / 6.0).exp() } else { (-1.0f64 / 6.0).exp() }).collect() } else { vec![1.0; n] };
                let s: f64 = p.iter().sum(); for x in p.iter_mut() { *x /= s; }
                loop { rounds += 1; let (u, o) = round(&ins, &p, t, 2.0 * l4 / t, &mut st, &mut g); used += u; if let Some(x) = o { break x; } } }
            _ => { let p: Vec<f64> = if mode == "alg1" { vec![1.0; n] } else if mode == "alg2" { ins.d.clone() } else { ins.d.iter().map(|x| (x * n as f64).min(1.0)).collect() };
                loop { rounds += 1; let (u, o) = cftp(&ins, &p, &mut f, &mut g); used += u; if let Some(x) = o { break x; } } }
        };
        cnt[out] += 1; s1 += used as f64; s2 += (used as f64).powi(2);
    }
    let r = reps as f64; let mean = s1 / r; let se = ((s2 / r - mean * mean).max(0.0) / r).sqrt();
    let (mut chi, mut cells, mut pe, mut po) = (0.0, 0, 0.0, 0.0);
    for x in 0..n { let e = ins.d[x] * r; if e < 10.0 { pe += e; po += cnt[x] as f64; } else { chi += (cnt[x] as f64 - e).powi(2) / e; cells += 1; } }
    if pe >= 10.0 { chi += (po - pe).powi(2) / pe; cells += 1; }
    let name = a[2].rsplit('/').next().unwrap().trim_end_matches(".txt");
    println!("{:6} {:13} outputs {:9} seed {:4} mean samples {:12.1} +- {:8.1}  learning {:4.2}  rounds {:8.2}  chi2 {:7.2} ({})", mode, name, reps, a[4], mean, se, learn as f64 / s1, rounds as f64 / r, chi, cells - 1);
    if n <= 6 { println!("       counts {:?}", cnt); println!("       D*N    {:?}", ins.d.iter().map(|x| (x * r).round()).collect::<Vec<_>>()); }
}
