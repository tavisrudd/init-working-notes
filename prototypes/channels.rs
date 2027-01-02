//! Three-channel follow-up policy at t=1/d and target gap g=t/h.
//! Output is setup price and the three coin numerators over h*d^3.
//! Price 8 marks infeasibility. The three channels together cost 7.

const NO_PLAN: [u64; 4] = [8, 0, 0, 0];

fn quote(a: u64, b: u64, c: u64) -> [u64; 4] {
    [
        3 * u64::from(a > 0) + 2 * u64::from(b > 0) + 2 * u64::from(c > 0),
        a,
        b,
        c,
    ]
}

fn direct(d: u64, h: u64, protect: bool) -> [u64; 4] {
    let limit = h * d.pow(3);
    let x = d * (1 + 2 * d).saturating_sub(d * h);
    let y = (1 + 2 * d * d).saturating_sub(d * h);
    if protect {
        // Losing A forces b >= X and c >= Y. Losing either specialist
        // requires A to cover that specialist's entire demand.
        if x.max(y) > limit {
            return NO_PLAN;
        }
        return quote(x.max(y), x, y);
    }
    // Pay for one specialist if only one direction needs improvement.
    if x == 0 && y <= limit {
        return quote(0, 0, y);
    }
    if y == 0 && x <= limit {
        return quote(0, x, 0);
    }
    if x.max(y) <= limit {
        return quote(x.max(y), 0, 0);
    }
    // In the supported family this is only d=h=1. Both demands are 2.
    if d == 1 && h == 1 {
        return quote(1, 1, 1);
    }
    NO_PLAN
}

fn corners(d: u64, h: u64, protect: bool) -> [u64; 4] {
    // Every minimum robust plan uses only 0, X, Y or the cap. Enumerate
    // their Cartesian product. Test each plan via the two original gap
    // ratios separately after each loss, including the no-loss case.
    let cap = h * d.pow(3);
    let options = [
        0,
        ((2 * d + 1) * d).saturating_sub(d * d * h),
        (2 * d * d + 1).saturating_sub(d * h),
        cap,
    ];
    let mut best = (NO_PLAN[0], u64::MAX, NO_PLAN);
    for a in options {
        for b in options {
            for c in options {
                if a.max(b).max(c) > cap {
                    continue;
                }
                let mut ok = true;
                for failure in 0..=if protect { 3 } else { 0 } {
                    let u = if failure == 1 { 0 } else { a };
                    let v = if failure == 2 { 0 } else { b };
                    let w = if failure == 3 { 0 } else { c };
                    ok &= (cap + d * (u + v)) * h * d >= cap * (1 + 2 * d);
                    ok &= (cap + d * d * (u + w)) * h * d >= cap * (1 + 2 * d * d);
                }
                if ok {
                    let plan = quote(a, b, c);
                    let cost = a * (d + 1) + b * d + c;
                    best = best.min((plan[0], cost, plan));
                }
            }
        }
    }
    best.2
}

pub fn batch(d: u32, h: u32, count: u32, mode: u32) -> [u64; 4] {
    assert!((1..=100).contains(&d) && (1..=16).contains(&h) && (1..=65536).contains(&count));
    let mut state = 0x802c_1284_cb64_18f9;
    let mut sum = [0; 4];
    for i in 0..count {
        let (d, h) = if i == 0 {
            (d.into(), h.into())
        } else {
            let v = super::next(&mut state);
            (1 + v % 100, 1 + (v >> 32) % 16)
        };
        let plan = if mode == 1 {
            corners(d, h, true)
        } else {
            direct(d, h, mode == 0)
        };
        for (a, b) in sum.iter_mut().zip(plan) {
            *a += b;
        }
    }
    sum
}

#[cfg(test)]
mod tests;
