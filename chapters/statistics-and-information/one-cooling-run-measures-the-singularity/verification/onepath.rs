// Simulation of one cooling path of the exact race.
//
// Loss: K = (x1 x2)^q on (0,1]^2, reference density 1 + x1. With s = log(1/K) and w = s/q the image of the reference
// measure has the density (w + 1 - e^{-w}) e^{-w} / q in s. So lambda = 1/q, m = 2, and F differs from its leading term
// by a relative error of exact order 1/log(1/a), as the theorem allows.
//
// For each path on 1 <= n <= e^T: winners and heights by a linear-time envelope sweep; then
//   count N of changes; S = |W| - nu(D), true nu, all of D (theory: mean 0, variance E|W|);
//   I = log V_t - log V_1 - log(Z(1)/Z(t)), Z by quadrature (theory: mean 0, variance <= pi^2/3);
//   the estimator of the theorem: cut s >= sqrt T, free fit of (alpha, l, kappa), m = 1 + round(kappa), refit of l;
//   the same refit with the true m on every path, with the normalised error T^{3/2}(l - lambda).
//
// usage: onepath Q T REPS SEED
struct Rng(u64);
impl Rng {
    fn u(&mut self) -> f64 { // splitmix64, value in (0,1)
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        ((z ^ (z >> 31)) >> 11) as f64 / 9007199254740992.0 + 5.6e-17
    }
    fn e(&mut self) -> f64 { -self.u().ln() }
}
const X: [f64; 5] = [0.0, 0.5384693101056831, -0.5384693101056831, 0.9061798459386640, -0.9061798459386640];
const G: [f64; 5] = [0.5688888888888889, 0.4786286704993665, 0.4786286704993665, 0.2369268850561891, 0.2369268850561891];

fn logf(s: f64, q: f64) -> f64 { let w = s / q; ((w + 1.0 - (-w).exp()) / q).ln() - w }

fn log_z(n: f64, q: f64) -> f64 { // integral over s in (0, log n + 60 q)
    let top = n.ln() + 60.0 * q; let m = (top / 0.05) as usize; let h = top / m as f64;
    let mut v = Vec::with_capacity(5 * m); let mut mx = f64::NEG_INFINITY;
    for i in 0..m { for z in 0..5 { let s = h * (i as f64 + 0.5 + 0.5 * X[z]);
        let l = logf(s, q) - n * (-s).exp() + (0.5 * h * G[z]).ln(); mx = mx.max(l); v.push(l) } }
    mx + v.iter().map(|l| (l - mx).exp()).sum::<f64>().ln()
}

fn solve(mut a: [[f64; 3]; 3], mut b: [f64; 3], d: usize) -> [f64; 3] {
    for i in 0..d { for j in i + 1..d { let f = a[j][i] / a[i][i];
        for k in i..d { a[j][k] -= f * a[i][k] } b[j] -= f * b[i] } }
    let mut x = [0.0; 3];
    for i in (0..d).rev() { let mut r = b[i]; for k in i + 1..d { r -= a[i][k] * x[k] } x[i] = r / a[i][i] }
    x
}

// Maximise sum_W g - int_D e^g, g = th.(1, s/T - 1/2, log(s/T)) - lam0 s + r. d = 3 free, d = 2 with th[2] fixed.
// win: s of winners; nd: (s, log of weight * y*). lam0 only centres the numbers.
fn fit(win: &[f64], nd: &[(f64, f64)], t: f64, lam0: f64, k0: f64, d: usize) -> [f64; 3] {
    let b = |s: f64| [1.0, s / t - 0.5, (s / t).ln()];
    let mut th = [0.0, 0.0, k0];
    let sw = { let mut v = [0.0; 3]; for &s in win { let z = b(s); for i in 0..3 { v[i] += z[i] } } v };
    let part = |th: &[f64; 3]| -> f64 { nd.iter().map(|&(s, w)| { let z = b(s);
        (w - lam0 * s + th[0] + th[1] * z[1] + th[2] * z[2]).exp() }).sum() };
    th[0] = (win.len() as f64 / part(&th)).ln();
    let obj = |th: &[f64; 3]| th[0] * sw[0] + th[1] * sw[1] + th[2] * sw[2] - part(th);
    let mut cur = obj(&th);
    for _ in 0..60 {
        let mut gr = sw; let mut he = [[0.0; 3]; 3];
        for &(s, w) in nd { let z = b(s); let e = (w - lam0 * s + th[0] + th[1] * z[1] + th[2] * z[2]).exp();
            for i in 0..3 { gr[i] -= e * z[i]; for j in 0..3 { he[i][j] += e * z[i] * z[j] } } }
        let st = solve(he, gr, d);
        let dec: f64 = (0..d).map(|i| st[i] * gr[i]).sum();
        if dec < 1e-12 { break }
        let mut a = 1.0;
        loop { let mut tr = th; for i in 0..d { tr[i] += a * st[i] }
            let o = obj(&tr); if o > cur || a < 1e-8 { th = tr; cur = o; break } a *= 0.5 }
    }
    [th[0], lam0 - th[1] / t, th[2]]
}

fn stats(v: &[f64]) -> (f64, f64, f64, f64) { // mean, variance, skewness, excess kurtosis
    let n = v.len() as f64; let m = v.iter().sum::<f64>() / n;
    let c = |p: i32| v.iter().map(|x| (x - m).powi(p)).sum::<f64>() / n;
    let s = c(2); (m, s * n / (n - 1.0), c(3) / s.powf(1.5), c(4) / s / s - 3.0)
}

fn main() {
    let a: Vec<f64> = std::env::args().skip(1).map(|x| x.parse().unwrap()).collect();
    let (q, t, reps) = (a[0], a[1], a[2] as usize); let mut g = Rng(a[3] as u64);
    let lam = 1.0 / q; let nmax = t.exp();
    let (z1, zt) = (log_z(1.0, q), log_z(nmax, q));
    let (mut cn, mut sc, mut ti, mut est, mut fin, mut all) = (vec![], vec![], vec![], vec![], vec![], vec![]);
    let mut wn = vec![]; let mut right = 0;
    let depth = 70.0; // expected number of points kept per unit of w; points above never win, up to about e^{-70 c}
    for _ in 0..reps {
        // Points by strips of width q in s, that is width 1 in w: majorant (j+2) e^{-w}/q ds dy, thinned.
        let mut p: Vec<(f64, f64, f64)> = vec![]; // s, k, log y
        let mut j = 0.0;
        while j < t / q + 45.0 {
            let mass = (j + 2.0) * (1.0 - (-1.0f64).exp()); // times e^{-j}
            let mut acc = g.e(); let st = p.len();
            while acc < depth {
                let w = j - (1.0 - g.u() * (1.0 - (-1.0f64).exp())).ln();
                if g.u() < (w + 1.0 - (-w).exp()) / (j + 2.0) { let s = w * q; p.push((s, (-s).exp(), (acc / mass).ln() + j)) }
                acc += g.e();
            }
            p[st..].sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
            j += 1.0;
        }
        // Envelope of log y + n k: winner at n = 1, then a stack over decreasing k.
        let mut c = 0;
        for i in 1..p.len() { if p[i].2 + p[i].1 < p[c].2 + p[c].1 { c = i } }
        let mut st: Vec<(usize, f64)> = vec![(c, 1.0)];
        for i in c + 1..p.len() {
            loop {
                let (o, b) = *st.last().unwrap();
                let n = (p[i].2 - p[o].2) / (p[o].1 - p[i].1);
                if st.len() > 1 && n <= b { st.pop(); continue }
                if n < nmax { st.push((i, n.max(1.0))) }
                break
            }
        }
        // Nodes of the region D: y* = V_n e^{-nk}, n the crossing between neighbours, n = 1 before, n = e^T after.
        let mut nd: Vec<(f64, f64)> = vec![];
        let l = st.len();
        let cut = t.sqrt();
        for e in 0..=l {
            let (lo, hi) = (if e == 0 { 0.0 } else { p[st[e - 1].0].0 }, if e == l { t.max(p[st[l - 1].0].0) + 45.0 * q } else { p[st[e].0].0 });
            let (i, n) = if e == l { (st[l - 1].0, nmax) } else { (st[e].0, st[e].1) };
            let lv = p[i].2 + n * p[i].1;
            // split at the cut, so that the restricted integral is a smooth quadrature too
            let ends = if lo < cut && cut < hi { vec![lo, cut, hi] } else { vec![lo, hi] };
            for r in ends.windows(2) { let m = ((r[1] - r[0]) / 0.4).ceil().max(1.0) as usize; let h = (r[1] - r[0]) / m as f64;
                for b in 0..m { for z in 0..5 { let s = r[0] + h * (b as f64 + 0.5 + 0.5 * X[z]);
                    nd.push((s, lv - n * (-s).exp() + (0.5 * h * G[z]).ln())) } } }
        }
        let area: f64 = nd.iter().map(|&(s, w)| (w + logf(s, q)).exp()).sum();
        cn.push(l as f64 - 1.0); wn.push(l as f64); sc.push(l as f64 - area);
        let (f, la) = (st[0].0, st[l - 1].0);
        ti.push(p[la].2 + nmax * p[la].1 - p[f].2 - p[f].1 - z1 + zt);
        let win: Vec<f64> = st.iter().map(|x| p[x.0].0).filter(|&s| s >= cut).collect();
        nd.retain(|x| x.0 >= cut);
        let fr = fit(&win, &nd, t, lam, 1.0, 3); est.push(fr[2]);
        let m = fr[2].round();
        let two = fit(&win, &nd, t, lam, 1.0, 2)[1]; all.push((two - lam) * t.powf(1.5));
        if m == 1.0 { right += 1; fin.push((two - lam) * t.powf(1.5)) }
    }
    let r = { let mut x = lam; let mut f = 1.0; while x < 30.0 { f *= x / (x + 0.5); x += 1.0 } // R(lam) = R(x) prod
        f * x.sqrt() * (1.0 - 1.0 / (8.0 * x) + 1.0 / (128.0 * x * x)) / std::f64::consts::PI.sqrt() };
    let rt = (1.0 - 1.0 / t.sqrt()).powi(3);
    let p = |s: &str, v: &[f64]| { let x = stats(v); println!("  {s}: mean {:.4} (s.e. {:.4}), variance {:.4}, skewness {:.3}, excess kurtosis {:.3}",
        x.0, (x.1 / v.len() as f64).sqrt(), x.1, x.2, x.3) };
    println!("K=(x1x2)^{q}, density 1+x1: lambda {lam}, m 2, T {t}, reps {reps}, R(lambda) {r:.5}");
    p("changes N", &cn); println!("    mean/T {:.4}, variance/T {:.4}", stats(&cn).0 / t, stats(&cn).1 / t);
    println!("  E|W| {:.4}", stats(&wn).0); p("|W| - nu(D)", &sc);
    p("integral of K - log Z(1)/Z(t)", &ti); println!("    bound pi^2/3 = {:.4}", std::f64::consts::PI.powi(2) / 3.0);
    p("kappa, free fit (true 1)", &est); println!("  right m: {:.4}", right as f64 / reps as f64);
    println!("  12 B = {:.3}; with the cut {:.3}", 12.0 / r, 12.0 / r / rt);
    p("T^1.5 (l - lambda), true m", &all); p("T^1.5 (l - lambda), paths with right m", &fin);
}
