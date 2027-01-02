//! Simulate the union cut of two equally sized fixed sets.
//! Each shared key gets only one draw, as in the original hash model.
use super::next;
pub const MAX: u32 = 1 << 17;
pub fn expectation(m: u32, denom: u32, bits: u32) -> f64 {
    let n = f64::from(m) * 4096.;
    let p = 1. / (f64::from(m) * f64::from(1u32 << bits));
    ((2. - 1. / f64::from(denom)) * n * (-p).ln_1p()).exp()
}
fn simulate<const DIRECT: bool>(m: u32, denom: u32, bits: u32, mut seed: u64) -> [u64; 4] {
    assert!(m.is_power_of_two() && (1024..=MAX).contains(&m));
    assert!(matches!(denom, 8 | 16) && matches!(bits, 8 | 12));
    let n = m * 4096;
    let distinct = u64::from(2 * n - n / denom);
    let mask = u64::from(m - 1);
    let mut seen = [0u64; MAX as usize / 64];
    let mut hits = 0;
    let mut mark = |draw: u64| {
        let b = (draw & mask) as usize;
        seen[b >> 6] |= 1u64 << (b & 63);
        hits += 1;
    };
    if DIRECT {
        // Independent high bits select the event and low bits its bucket.
        for _ in 0..distinct {
            let draw = next(&mut seed);
            if draw >> (64 - bits) == 0 {
                mark(draw);
            }
        }
    } else {
        // Inverse geometric gaps skip keys which cannot change the statistic.
        let scale = 1. / (-1. / f64::from(1u32 << bits)).ln_1p();
        let mut pos = 0;
        loop {
            let u = ((next(&mut seed) >> 12) as f64 + 0.5) / 4503599627370496.;
            pos += 1 + (u.ln() * scale) as u64;
            if pos > distinct {
                break;
            }
            mark(next(&mut seed));
        }
    }
    let empty = m - seen[..m as usize / 64]
        .iter()
        .map(|v| v.count_ones())
        .sum::<u32>();
    let midpoint = 0.5 * f64::from(m) * (expectation(m, 16, bits) + expectation(m, 8, bits));
    [
        empty.into(),
        hits,
        distinct,
        u64::from(f64::from(empty) > midpoint),
    ]
}
pub fn trial(m: u32, denom: u32, bits: u32, direct: bool, index: u32) -> [u64; 4] {
    let seed = 0x60b4_1d59_1729_e128u64.wrapping_add(u64::from(index) << 32);
    if direct {
        simulate::<true>(m, denom, bits, seed)
    } else {
        simulate::<false>(m, denom, bits, seed)
    }
}
