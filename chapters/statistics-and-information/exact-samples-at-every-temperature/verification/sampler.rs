// Direct independent sampling of  rho e^{-nK}  from a certified atlas, and evidence by counting.
// Floating point throughout: the simulation tests the theorems, the atlas bounds are proved by check_atlas.py.
//
//   sampler evidence MODEL n M seed [s11 s12 s21 s22]   one JSON line: envelope mass, counts, evidence, regional shares
//   sampler reweight n M seed s11 s12 s21 s22        second route to the evidence of rrr with data
//   sampler rates    M seed                             acceptance of the two chart samplers for nearly equal rates
//   sampler path     MODEL levels reps seed             one Poisson process for all n in [0, 2^levels]
// MODEL: circle (flat and quadratic well, rho = exp(-3.5 cos x)), rrr (reduced rank regression, 2 inputs, 2 hidden, 2 outputs).
// Build: rustc -O -C target-cpu=native sampler.rs
use std::f64::consts::PI;

struct Rng([u64; 4]);
impl Rng {
    fn new(seed: u64) -> Rng {
        let mut z = seed;
        let mut s = [0u64; 4];
        for x in s.iter_mut() {
            z = z.wrapping_add(0x9E3779B97F4A7C15);
            let mut y = z;
            y = (y ^ (y >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
            y = (y ^ (y >> 27)).wrapping_mul(0x94D049BB133111EB);
            *x = y ^ (y >> 31);
        }
        Rng(s)
    }
    fn next(&mut self) -> u64 {
        let s = &mut self.0;
        let r = s[0].wrapping_add(s[3]).rotate_left(23).wrapping_add(s[0]);
        let t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = s[3].rotate_left(45);
        r
    }
    fn u(&mut self) -> f64 {
        ((self.next() >> 11) as f64 + 0.5) / 9007199254740992.0
    }
    fn exp(&mut self) -> f64 {
        -self.u().ln()
    }
    fn normal(&mut self) -> f64 {
        (2.0 * self.exp()).sqrt() * (2.0 * PI * self.u()).cos()
    }
    // log of a Gamma(a,1) variable, Marsaglia and Tsang, with the usual boost for a<1
    fn ln_gamma_var(&mut self, a: f64) -> f64 {
        if a < 1.0 {
            return self.ln_gamma_var(a + 1.0) + self.u().ln() / a;
        }
        let d = a - 1.0 / 3.0;
        let c = 1.0 / (9.0 * d).sqrt();
        loop {
            let x = self.normal();
            let v = 1.0 + c * x;
            if v > 0.0 {
                let v3 = v * v * v;
                if self.u().ln() < 0.5 * x * x + d - d * v3 + d * v3.ln() {
                    return d.ln() + v3.ln();
                }
            }
        }
    }
}

fn lgamma(x: f64) -> f64 {
    if x < 10.0 {
        return lgamma(x + 1.0) - x.ln();
    }
    let y = 1.0 / (x * x);
    (x - 0.5) * x.ln() - x + 0.5 * (2.0 * PI).ln() + (1.0 / 12.0 - y * (1.0 / 360.0 - y * (1.0 / 1260.0 - y / 1680.0))) / x
}

// log of  int_0^1 s^{a-1} e^{-N s} ds
fn ln_mass(a: f64, n: f64) -> f64 {
    if n < a + 1.0 {
        // e^{-n} sum_k n^k / (a (a+1) ... (a+k))
        let (mut term, mut sum, mut k) = (1.0 / a, 1.0 / a, 1.0);
        while term > 1e-17 * sum {
            term *= n / (a + k);
            sum += term;
            k += 1.0;
        }
        return sum.ln() - n;
    }
    // Gamma(a) N^{-a} (1 - Q), with Lentz's continued fraction for the upper tail
    let tiny = 1e-300;
    let mut b = n + 1.0 - a;
    let mut c = 1.0 / tiny;
    let mut d = 1.0 / b;
    let mut h = d;
    for i in 1..100000 {
        let an = -(i as f64) * (i as f64 - a);
        b += 2.0;
        d = an * d + b;
        if d.abs() < tiny { d = tiny; }
        c = b + an / c;
        if c.abs() < tiny { c = tiny; }
        d = 1.0 / d;
        h *= d * c;
        if (d * c - 1.0).abs() < 1e-16 { break; }
    }
    let q = (a * n.ln() - n - lgamma(a)).exp() * h;
    lgamma(a) - a * n.ln() + (-q).ln_1p()
}

// T with density proportional to exp(-a t - N e^{-t}) on t>0, exact with acceptance at least 0.24 for all a, N
fn base(r: &mut Rng, a: f64, n: f64) -> f64 {
    if n >= a.max(1.0) {
        loop {
            let t = n.ln() - r.ln_gamma_var(a);
            if t > 0.0 { return t; }
        }
    }
    if n <= 1.0 {
        loop {
            let t = r.exp() / a;
            if r.u() < (-n * (-t).exp()).exp() { return t; }
        }
    }
    let b = 1.0 / n.sqrt();
    let rate = a - n * (-b).exp();
    loop {
        let t = r.exp() / rate;
        if r.u() < (-n * ((-t).exp() - (-b).exp() + (-b).exp() * (t - b))).exp() { return t; }
    }
}

// The monomial part of a chart: coordinates with q>0, sorted so that the m minimal rates come first.
struct Cube { a: Vec<f64>, q: Vec<f64>, idx: Vec<usize>, free: Vec<usize>, lam: f64, m: usize, del: Vec<f64> }
impl Cube {
    fn new(a: &[f64], q: &[f64]) -> Cube {
        let mut idx: Vec<usize> = (0..a.len()).filter(|&j| q[j] > 0.0).collect();
        let free = (0..a.len()).filter(|&j| q[j] == 0.0).collect();
        idx.sort_by(|&i, &j| (a[i] / q[i]).partial_cmp(&(a[j] / q[j])).unwrap());
        let lam = if idx.is_empty() { 0.0 } else { a[idx[0]] / q[idx[0]] };
        let m = idx.iter().filter(|&&j| a[j] / q[j] == lam).count();
        let del = idx[m..].iter().map(|&j| a[j] / q[j] - lam).collect();
        Cube { a: a.to_vec(), q: q.to_vec(), idx, free, lam, m, del }
    }
    fn ln_h(&self, t: f64) -> f64 {
        (self.m as f64 - 1.0) * t.ln() + self.del.iter().map(|d| (-(-d * t).exp_m1() / d).ln()).sum::<f64>()
    }
    fn theta(&self, t: f64) -> f64 {
        (self.m as f64 - 1.0) / t + self.del.iter().map(|d| d / (d * t).exp_m1()).sum::<f64>()
    }
    fn ln_env(&self, t0: f64, n: f64) -> f64 {
        let th = self.theta(t0);
        self.ln_h(t0) - th * t0 + ln_mass(self.lam - th, n)
    }
    // tangent point: minimiser of the envelope mass
    fn tangent(&self, n: f64) -> f64 {
        if self.m == 1 && self.del.is_empty() { return 1.0; }
        let (mut lo, mut hi) = (1e-9f64, 1e9f64);
        for _ in 0..200 {
            let mid = (lo * hi).sqrt();
            if self.theta(mid) >= self.lam { lo = mid } else { hi = mid }
        }
        let (mut x, mut y) = ((hi * (1.0 + 1e-9)).ln(), ((n + 2.0).ln() * 100.0 + 1e4 * hi).ln());
        let g = 0.6180339887498949;
        for _ in 0..90 {
            let (p, q) = (y - g * (y - x), x + g * (y - x));
            if self.ln_env(p.exp(), n) < self.ln_env(q.exp(), n) { y = q } else { x = p }
        }
        (0.5 * (x + y)).exp()
    }
    // log of the envelope mass of  int x^{a-1} e^{-n x^q}
    fn ln_total(&self, t0: f64, n: f64) -> f64 {
        let mut s: f64 = self.free.iter().map(|&j| -self.a[j].ln()).sum();
        if !self.idx.is_empty() {
            s += self.idx.iter().map(|&j| -self.q[j].ln()).sum::<f64>() - lgamma(self.m as f64) + self.ln_env(t0, n);
        }
        s
    }
    // one proposal; Some((log coordinates, T)) if the monomial part accepts
    fn propose(&self, r: &mut Rng, t0: f64, n: f64) -> Option<(Vec<f64>, f64)> {
        let mut l = vec![0.0; self.a.len()];
        for &j in &self.free { l[j] = r.u().ln() / self.a[j]; }
        if self.idx.is_empty() { return Some((l, 0.0)); }
        let th = self.theta(t0);
        let t = base(r, self.lam - th, n);
        if r.u().ln() > self.ln_h(t) - self.ln_h(t0) - th * (t - t0) { return None; }
        let mut rest = t;
        for (i, d) in self.del.iter().enumerate() {
            let v = -(r.u() * (-d * t).exp_m1()).ln_1p() / d;
            rest -= v;
            l[self.idx[self.m + i]] = -v / self.q[self.idx[self.m + i]];
        }
        if rest <= 0.0 || (self.m > 1 && r.u().ln() > (self.m as f64 - 1.0) * (rest / t).ln()) { return None; }
        let e: Vec<f64> = (0..self.m).map(|_| r.exp()).collect();
        let s: f64 = e.iter().sum();
        for i in 0..self.m { l[self.idx[i]] = -rest * e[i] / s / self.q[self.idx[i]]; }
        Some((l, t))
    }
}

// A chart: K >= kappa + c x^q, amplitude <= ap. eval gives (amplitude, (K-kappa)/x^q, point).
struct Chart { cube: Cube, kappa: f64, c: f64, ap: f64, eval: Box<dyn Fn(&[f64]) -> (f64, f64, Vec<f64>)> }

struct Tuned { t0: Vec<f64>, ln_e: Vec<f64>, e: f64, cum: Vec<f64> }
fn tune(ch: &[Chart], n: f64) -> Tuned {
    let t0: Vec<f64> = ch.iter().map(|c| c.cube.tangent(n * c.c)).collect();
    let ln_e: Vec<f64> = ch.iter().zip(&t0).map(|(c, &t)| c.ap.ln() - n * c.kappa + c.cube.ln_total(t, n * c.c)).collect();
    let mut s = 0.0;
    let cum = ln_e.iter().map(|x| { s += x.exp(); s }).collect();
    Tuned { t0, ln_e, e: s, cum }
}
struct Hit { chart: usize, nk: f64, k: f64, p: Vec<f64> }
fn shot(ch: &[Chart], tu: &Tuned, r: &mut Rng, n: f64) -> (usize, Option<Hit>) {
    let u = r.u() * tu.e;
    let i = tu.cum.iter().position(|&c| u < c).unwrap_or(ch.len() - 1);
    let c = &ch[i];
    let Some((l, t)) = c.cube.propose(r, tu.t0[i], n * c.c) else { return (i, None) };
    let (a, unit, p) = (c.eval)(&l);
    let xq = (-t).exp();
    if r.u() >= a / c.ap * (-n * xq * (unit - c.c)).exp() { return (i, None); }
    let k = c.kappa + unit * xq;
    (i, Some(Hit { chart: i, nk: n * k, k, p }))
}

const ETA: f64 = 3.5;
fn circle() -> Vec<Chart> {
    let e = std::f64::consts::E;
    let mut v = Vec::new();
    // flat well: s = sin(x/2) = u/4, K = 32 s^8 (1-w) e^{3-6w}, w = s^2; factor 2 for the two signs of x
    let f = |w: f64| (1.0 - w) * (3.0 - 6.0 * w).exp();
    let s8 = 32.0 / 65536.0;
    v.push(Chart {
        cube: Cube::new(&[1.0], &[8.0]), kappa: 0.0, c: s8 * f(1.0 / 16.0),
        ap: 2.0 * 0.5 * (-ETA * 0.875).exp() / (15.0f64 / 16.0).sqrt(),
        eval: Box::new(move |l| {
            let w = (2.0 * l[0]).exp() / 16.0;
            (2.0 * 0.5 * (-ETA * (1.0 - 2.0 * w)).exp() / (1.0 - w).sqrt(), s8 * f(w), vec![w])
        }),
    });
    // quadratic well: r = cos(x/2) = u/4, K = 32 r^2 (1-w)^4 e^{-3+6w}, w = r^2
    v.push(Chart {
        cube: Cube::new(&[1.0], &[2.0]), kappa: 0.0, c: 2.0 / (e * e * e), ap: 2.0 * 0.5 * ETA.exp(),
        eval: Box::new(|l| {
            let w = (2.0 * l[0]).exp() / 16.0;
            (2.0 * 0.5 * (ETA * (1.0 - 2.0 * w)).exp() / (1.0 - w).sqrt(), 2.0 * (1.0 - w).powi(4) * (6.0 * w - 3.0).exp(), vec![1.0 - w])
        }),
    });
    // off the zero set: w = sin^2(x/2) in [j/16,(j+1)/16], j = 1..14
    let k = |w: f64| 32.0 * w.powi(4) * (1.0 - w) * (3.0 - 6.0 * w).exp();
    for j in 1..15 {
        let (a, b) = (j as f64 / 16.0, (j + 1) as f64 / 16.0);
        v.push(Chart {
            cube: Cube::new(&[1.0], &[0.0]), kappa: k(a).min(k(b)), c: 0.0,
            ap: 2.0 / 16.0 * (-ETA * (1.0 - 2.0 * b)).exp() / (a * (1.0 - a)).min(b * (1.0 - b)).sqrt(),
            eval: Box::new(move |l| {
                let w = a + l[0].exp() / 16.0;
                (2.0 / 16.0 * (-ETA * (1.0 - 2.0 * w)).exp() / (w * (1.0 - w)).sqrt(), k(w) - k(a).min(k(b)), vec![w])
            }),
        });
    }
    v
}
// K = |BA|^2/2, A = U diag(s, s t) V^T uniform in the operator ball, (b1 b2) = BU uniform in the Frobenius ball.
// The point is (s, t, rho1, rho2). Angles are drawn separately, only when the data term needs them.
fn rrr() -> Vec<Chart> {
    let mut v = Vec::new();
    v.push(Chart { // rho1 <= t rho2: rho1 = t z rho2, rho2 = sigma/sqrt(1+t^2 z^2); x = (s,t,sigma,z)
        cube: Cube::new(&[4.0, 3.0, 4.0, 2.0], &[2.0, 2.0, 2.0, 0.0]), kappa: 0.0, c: 0.5, ap: 48.0,
        eval: Box::new(|l| {
            let (s, t, g, z) = (l[0].exp(), l[1].exp(), l[2].exp(), l[3].exp());
            let d = 1.0 + t * t * z * z;
            (48.0 * (1.0 - t * t) / (d * d), 0.5 * (1.0 + z * z) / d, vec![s, t, t * z * g / d.sqrt(), g / d.sqrt()])
        }),
    });
    v.push(Chart { // t rho2 <= rho1 <= rho2: rho1 = z rho2, t = z y; x = (s,z,sigma,y)
        cube: Cube::new(&[4.0, 3.0, 4.0, 1.0], &[2.0, 2.0, 2.0, 0.0]), kappa: 0.0, c: 0.25, ap: 48.0,
        eval: Box::new(|l| {
            let (s, z, g, y) = (l[0].exp(), l[1].exp(), l[2].exp(), l[3].exp());
            let d = 1.0 + z * z;
            (48.0 * (1.0 - z * z * y * y) / (d * d), 0.5 * (1.0 + y * y) / d, vec![s, z * y, z * g / d.sqrt(), g / d.sqrt()])
        }),
    });
    v.push(Chart { // rho2 <= rho1: rho2 = z rho1; x = (s,sigma,t,z)
        cube: Cube::new(&[4.0, 4.0, 1.0, 2.0], &[2.0, 2.0, 0.0, 0.0]), kappa: 0.0, c: 0.25, ap: 48.0,
        eval: Box::new(|l| {
            let (s, g, t, z) = (l[0].exp(), l[1].exp(), l[2].exp(), l[3].exp());
            let d = 1.0 + z * z;
            (48.0 * (1.0 - t * t) / (d * d), 0.5 * (1.0 + t * t * z * z) / d, vec![s, t, g / d.sqrt(), z * g / d.sqrt()])
        }),
    });
    v
}

// sqrt(n) <S,BA> with the angles drawn uniformly: BA = b1 (s v1)^T + b2 (s t v2)^T, (v1 v2) Haar in O(2)
fn data_term(r: &mut Rng, p: &[f64], n: f64, d: &[f64; 4]) -> f64 {
    let (s, t, r1, r2) = (p[0], p[1], p[2], p[3]);
    let (th, ph, v) = (2.0 * PI * r.u(), 2.0 * PI * r.u(), 2.0 * PI * r.u());
    let flip = if r.u() < 0.5 { 1.0 } else { -1.0 };
    let (v1, v2) = ((v.cos(), v.sin()), (-flip * v.sin(), flip * v.cos()));
    let (b1, b2) = ((r1 * th.cos(), r1 * th.sin()), (r2 * ph.cos(), r2 * ph.sin()));
    let e = |b: (f64, f64), w: (f64, f64)| d[0] * b.0 * w.0 + d[1] * b.0 * w.1 + d[2] * b.1 * w.0 + d[3] * b.1 * w.1;
    n.sqrt() * s * (e(b1, v1) + t * e(b2, v2))
}

// Second route to the evidence with data: samples without data, reweighted by exp(sqrt(n)<S,BA>).
fn reweight(n: f64, m: u64, seed: u64, d: [f64; 4]) {
    let ch = rrr();
    let tu = tune(&ch, n);
    let mut r = Rng::new(seed);
    let (mut a, mut w1, mut w2) = (0u64, 0.0, 0.0);
    for _ in 0..m {
        if let (_, Some(h)) = shot(&ch, &tu, &mut r, n) {
            a += 1;
            let w = data_term(&mut r, &h.p, n, &d).exp();
            w1 += w;
            w2 += w * w;
        }
    }
    let z = tu.e * w1 / m as f64;
    println!("{{\"n\":{:e},\"seed\":{},\"M\":{},\"A\":{},\"Z\":{:.8e},\"rel_se\":{:.3e}}}", n, seed, m, a, z, (w2 * m as f64 / (w1 * w1) - 1.0).sqrt() / (m as f64).sqrt());
}

fn evidence(model: &str, n: f64, m: u64, seed: u64, data: Option<[f64; 4]>) {
    let ch = if model == "circle" { circle() } else { rrr() };
    let mut r = Rng::new(seed);
    // data term sqrt(n)<S,BA> <= h sqrt(2nK) <= eta nK + h^2/(2 eta); eta minimises h^2/(2 eta) - lambda log(1-eta)
    let h2: f64 = data.map_or(0.0, |s| s.iter().map(|x| x * x).sum());
    let eta = if h2 > 0.0 { let b = h2 / 3.0; (-b + (b * b + 4.0 * b).sqrt()) / 2.0 } else { 0.0 };
    let ln_f = if h2 > 0.0 { h2 / (2.0 * eta) } else { 0.0 };
    let nn = n * (1.0 - eta);
    let tu = tune(&ch, nn);
    let mut prop = vec![0u64; ch.len()];
    let mut acc = vec![0u64; ch.len()];
    let (mut nk, mut nk2) = (0.0, 0.0);
    for _ in 0..m {
        let (i, hit) = shot(&ch, &tu, &mut r, nn);
        prop[i] += 1;
        let Some(hit) = hit else { continue };
        let mut knk = hit.nk;
        if let Some(d) = data {
            knk = hit.k * n;
            let lin = data_term(&mut r, &hit.p, n, &d);
            let ln_acc = lin - eta * knk - ln_f;
            assert!(ln_acc < 1e-9);
            if r.u().ln() > ln_acc { continue; }
        }
        acc[hit.chart] += 1;
        nk += knk;
        nk2 += knk * knk;
    }
    let a: u64 = acc.iter().sum();
    let e = tu.e * ln_f.exp();
    let af = a as f64;
    println!(
        "{{\"model\":\"{}\",\"n\":{:e},\"seed\":{},\"M\":{},\"A\":{},\"E\":{:.12e},\"Z\":{:.8e},\"rel_se\":{:.3e},\"eta\":{:.17e},\"h2\":{:.17e},\"mean_nK\":{:.6},\"var_nK\":{:.6},\"proposed\":{:?},\"accepted\":{:?},\"t0\":{:?},\"ln_e\":{:?}}}",
        model, n, seed, m, a, e, e * af / m as f64, ((1.0 - af / m as f64) / af).sqrt(), eta, h2, nk / af,
        nk2 / af - (nk / af) * (nk / af), prop, acc, tu.t0, tu.ln_e
    );
}

// Nearly equal rates: d = 3, lambda = 1/2 for two coordinates and 1/2 + delta for one; then one minimal and two near ones.
fn rates(m: u64, seed: u64) {
    let mut r = Rng::new(seed);
    for dims in [(2usize, 1usize), (1, 2), (3, 3)] {
        for del in [1.0, 0.1, 0.01, 0.001] {
            for n in [0.0, 1e2, 1e6, 1e12, 1e100] {
                let d = dims.0 + dims.1;
                let q = vec![2.0; d];
                let a: Vec<f64> = (0..d).map(|j| if j < dims.0 { 1.0 } else { 1.0 + 2.0 * del }).collect();
                let c = Cube::new(&a, &q);
                let t0 = c.tangent(n);
                let ok = (0..m).filter(|_| c.propose(&mut r, t0, n).is_some()).count() as f64 / m as f64;
                // the other proposal: S ~ s^{m-1} e^{-lam s - n e^{-s}}, W = sum of Exp(del), accept (1-W/S)_+^{m-1}
                let s_law = Cube::new(&a[..dims.0], &q[..dims.0]);
                let ts = s_law.tangent(n);
                let (mut hits, mut tries) = (0u64, 0u64);
                while tries < m {
                    let Some((_, s)) = s_law.propose(&mut r, ts, n) else { continue };
                    tries += 1;
                    let w: f64 = (0..dims.1).map(|_| r.exp() / del).sum();
                    if w <= s && r.u() < (1.0 - w / s).powi(dims.0 as i32 - 1) { hits += 1; }
                }
                println!("{{\"min\":{},\"other\":{},\"delta\":{},\"n\":{:e},\"M\":{},\"tangent\":{:.5},\"exponential\":{:.5}}}", dims.0, dims.1, del, n, m, ok, hits as f64 / m as f64);
            }
        }
    }
}

// One Poisson process of intensity rho x dy; X_t minimises y e^{tK} over its points, for all t in [0, 2^levels].
fn path(model: &str, levels: usize, reps: u64, seed: u64) {
    let ch = if model == "circle" { circle() } else { rrr() };
    let mut r = Rng::new(seed);
    let lev: Vec<f64> = (0..levels + 2).map(|l| if l == 0 { 0.0 } else { 2f64.powi(l as i32 - 1) }).collect();
    let tu: Vec<Tuned> = lev.iter().map(|&n| tune(&ch, n)).collect();
    let mut jumps = vec![0u64; levels + 1];
    let mut sq = 0.0;
    let mut props = vec![0u64; levels + 1];
    let mut inv = vec![0.0; levels + 2]; // mean of V_n, whose expectation is 1/Z(n)
    for _ in 0..reps {
        let mut pts: Vec<(f64, f64)> = Vec::new(); // (log y, K)
        let mut done: Vec<(f64, f64)> = Vec::new(); // explored: log y + n K <= log v
        for l in 0..=levels {
            let (n, nn) = (lev[l], lev[l + 1]);
            let mut best = pts.iter().map(|p| p.0 + nn * p.1).fold(f64::INFINITY, f64::min);
            let mut u = 0.0;
            loop {
                u += r.exp() / tu[l].e;
                if u.ln() > best { break; }
                props[l] += 1;
                if let (_, Some(h)) = shot(&ch, &tu[l], &mut r, n) {
                    let ly = u.ln() - n * h.k;
                    if done.iter().any(|d| ly + d.0 * h.k <= d.1) { continue; }
                    pts.push((ly, h.k));
                    best = best.min(ly + nn * h.k);
                }
            }
            done.push((n, best));
            inv[l + 1] += best.exp() / reps as f64;
            // breakpoints of the lower envelope on [n, nn]
            let mut t = n;
            let mut cur = pts.iter().cloned().fold((f64::INFINITY, 0.0), |b, p| {
                let (x, y) = (p.0 + t * p.1, b.0 + t * b.1);
                if x < y || (x == y && p.1 < b.1) || !y.is_finite() { p } else { b }
            });
            loop {
                let next = pts.iter().filter(|p| p.1 < cur.1).map(|p| ((p.0 - cur.0) / (cur.1 - p.1), *p)).fold((f64::INFINITY, cur), |b, x| if x.0 < b.0 { x } else { b });
                if next.0 > nn { break; }
                t = next.0;
                cur = next.1;
                if t > n { jumps[l] += 1; }
            }
            // keep only points that can still win: those on the envelope at nn or beyond
            let v = cur.0 + nn * cur.1;
            pts.retain(|p| p.1 <= cur.1 || p.0 + nn * p.1 <= v);
        }
    }
    for j in &jumps { sq += *j as f64; }
    let tail: u64 = jumps[levels / 2..].iter().sum();
    let ln2 = 2f64.ln();
    println!(
        "{{\"model\":\"{}\",\"levels\":{},\"reps\":{},\"seed\":{},\"jumps_total_mean\":{:.4},\"jumps_per_unit_log_n_upper_half\":{:.5},\"jumps_per_level\":{:?},\"proposals_per_level\":{:?},\"Z_from_V\":{:?}}}",
        model, levels, reps, seed, sq / reps as f64, tail as f64 / reps as f64 / ((levels + 1 - levels / 2) as f64 * ln2),
        jumps.iter().map(|&j| j as f64 / reps as f64).collect::<Vec<_>>(),
        props.iter().map(|&j| j as f64 / reps as f64).collect::<Vec<_>>(),
        inv[1..].iter().map(|x| 1.0 / x).collect::<Vec<_>>()
    );
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let f = |i: usize| a[i].parse::<f64>().unwrap();
    match a[1].as_str() {
        "evidence" => evidence(&a[2], f(3), f(4) as u64, f(5) as u64, if a.len() > 9 { Some([f(6), f(7), f(8), f(9)]) } else { None }),
        "reweight" => reweight(f(2), f(3) as u64, f(4) as u64, [f(5), f(6), f(7), f(8)]),
        "rates" => rates(f(2) as u64, f(3) as u64),
        "path" => path(&a[2], f(3) as usize, f(4) as u64, f(5) as u64),
        _ => panic!("see the header"),
    }
}
