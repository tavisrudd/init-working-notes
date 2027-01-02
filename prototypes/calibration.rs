//! Exact integer decisions for two prediction-set calibrations.
//! Rates are in whole percent. All supported arrays have fixed capacity.
use super::next;

const MAX: usize = 16_383;
const COMMON: u128 = 1_182_266_884_102_822_267_511_361_600; // lcm(1,...,64)

/// Descending ranks for Bonferroni, the harmonic factor and the race bound.
/// A zero rank stands for an infinite cutoff.
pub fn ranks(k: u32, m: u32, percent: u32) -> [u32; 3] {
    assert!(k.is_power_of_two() && k <= 64);
    assert!((1..=MAX as u32).contains(&m) && (1..=50).contains(&percent));
    let upper = (m + 1) * percent;
    let h: u128 = (1..=k).map(|i| COMMON / u128::from(i)).sum();
    let harmonic = (u128::from(upper) * COMMON / (100 * h)) as u32;
    // ln(2) < 693148 / 10^6. Square only when the right side is nonnegative.
    let log = 693_148 * u128::from(k.ilog2());
    let mut lo = 0;
    let mut hi = upper / 100 + 1;
    while lo + 1 < hi {
        let j = (lo + hi) / 2;
        let a = u128::from(upper) * 10_000;
        let b = u128::from(j) * 1_000_000;
        if a >= b + log && (a - b - log).pow(2) >= 2 * b * log {
            lo = j;
        } else {
            hi = j;
        }
    }
    [upper / (100 * k), harmonic, lo]
}

fn order(values: &mut [u32], index: usize, sort: bool) -> u32 {
    if sort {
        values.sort_unstable();
        values[index]
    } else {
        *values.select_nth_unstable(index).1
    }
}

/// Each row has k nonnegative scores in common units. Choose the smallest
/// radius, breaking ties by column. The third mode uses Bonferroni.
pub fn scores(k: u32, m: u32, percent: u32, mode: u32) -> [u64; 4] {
    let [bon, harmonic, race] = ranks(k, m, percent);
    let j = if mode == 2 { bon } else { harmonic.max(race) };
    if j == 0 {
        return [0; 4];
    }
    let mut state = 0x2228_d1ea_5cab_8174;
    let mut buffer = [0u32; MAX];
    let values = &mut buffer[..m as usize];
    let mut best = (u32::MAX, 0);
    for i in 1..=k {
        for x in &mut *values {
            *x = (next(&mut state) >> 48) as u32;
        }
        best = best.min((order(values, (m - j) as usize, mode == 1), i));
    }
    [
        u64::from(j),
        u64::from(best.0),
        u64::from(best.1),
        u64::from(harmonic),
    ]
}

/// Largest admissible rank for balanced folds. The earlier formula uses
/// the minimum of two additive corrections at level ell / (n+1).
pub fn cv_rank(k: u32, n: u32, percent: u32, earlier: bool) -> u32 {
    assert!((2..=64).contains(&k) && (k..=MAX as u32).contains(&n) && n % k == 0);
    assert!((1..=50).contains(&percent));
    let (k, n, t) = (u64::from(k), u64::from(n), u64::from(percent));
    let m = n / k;
    if earlier {
        let a = (2 * (k - 1), k * (m + 1));
        let b = (m - 1, m * (k + 1));
        let (p, q) = if a.0 * b.1 <= b.0 * a.1 { a } else { b };
        ((t * q).saturating_sub(100 * p) * (n + 1) / (200 * q)) as u32
    } else {
        let (p, q) = if m == 1 { (1, 1) } else { (n - 2, n - m - 1) };
        ((200 * q + t * (n * q + p) - 100 * p) / (200 * q)) as u32
    }
}

/// Intercept-only least squares. All folds use the same training size.
/// Endpoints are shifted by 65536 in the output to keep all fields unsigned.
pub fn cv(k: u32, n: u32, percent: u32, mode: u32) -> [u64; 4] {
    let ell = cv_rank(k, n, percent, mode == 2);
    if ell == 0 {
        return [0; 4];
    }
    let mut y = [0u32; MAX];
    let mut sums = [0u32; 64];
    let mut total = 0;
    let mut state = 0xc7f7_31ae_a27c_9581;
    for (i, v) in y[..n as usize].iter_mut().enumerate() {
        *v = (next(&mut state) >> 50) as u32;
        sums[i % k as usize] += *v;
        total += *v;
    }
    let mut low = [0u32; MAX];
    let mut high = [0u32; MAX];
    let d = n - n / k;
    for i in 0..n as usize {
        let fit = total - sums[i % k as usize];
        let err = (y[i] * d).abs_diff(fit);
        let center = 65_536 * d + fit;
        low[i] = center - err;
        high[i] = center + err;
    }
    let l = order(&mut low[..n as usize], (ell - 1) as usize, mode == 1);
    let h = order(&mut high[..n as usize], (n - ell) as usize, mode == 1);
    [ell.into(), l.into(), h.into(), d.into()]
}
