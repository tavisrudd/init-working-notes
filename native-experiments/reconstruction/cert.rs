// All checker probabilities use multiples of 2^-52. No floating point in
// the verification of a proposed partition, block settings and count law.
pub const S: u64 = 1 << 52;
fn scale(x: u64, a: u64, b: u64, up: bool) -> u64 {
    let num = (x as u128) * (a as u128);
    let y = if up {
        num.div_ceil(b as u128)
    } else {
        num / (b as u128)
    };
    u64::try_from(y).unwrap()
}
pub fn law(values: &[f64]) -> Vec<u64> {
    let mut q: Vec<_> = values
        .iter()
        .map(|&x| (x * S as f64).floor() as u64)
        .collect();
    let j = q.iter().enumerate().max_by_key(|&(_, x)| x).unwrap().0;
    let total = q.iter().sum::<u64>();
    let mirror = q.len() - 1 - j;
    if total.abs_diff(S) % 2 == 0 {
        let half = (q[j] + S / 2) - total / 2;
        q[j] = half;
        q[mirror] = (q[mirror] + S / 2) - total / 2;
    } else {
        assert_eq!(q.len() % 2, 1);
        let mid = q.len() / 2;
        q[mid] = (q[mid] + S) - total;
    }
    q
}
fn step(previous: [u64; 2], a: u64, b: u64) -> [u64; 2] {
    assert!(a <= b && b > 0);
    [
        scale(previous[0], a, b, false),
        scale(previous[1], a, b, true),
    ]
}
pub fn lower(row: &mut [[u64; 2]], k: u64, h: u64) {
    let m = row.len() as u64 - 1;
    assert!(k <= h && h > 0 && h <= 65536 && m <= 1024);
    let mode = ((m + 1) * k / h).min(m);
    row[mode as usize] = [S, S];
    for i in (1..=mode).rev() {
        row[i as usize - 1] = step(row[i as usize], i * (h - k), (m + 1 - i) * k);
    }
    for i in mode + 1..=m {
        row[i as usize] = step(row[i as usize - 1], (m + 1 - i) * k, i * (h - k));
    }
    let upper: u64 = row.iter().map(|x| x[1]).sum();
    for a in row {
        a[0] = scale(a[0], S, upper, false);
    }
}

pub fn check(
    q: &[u64],
    cuts: &[usize],
    settings: &[u64],
    h: u64,
    adaptive: bool,
) -> (u64, u64, u64) {
    assert!((2..=1025).contains(&q.len()));
    assert!(q.iter().all(|&x| x <= S));
    assert_eq!(q.iter().sum::<u64>(), S);
    assert_eq!(cuts[0], 0);
    assert_eq!(cuts.last(), Some(&q.len()));
    assert_eq!(settings.len() + 1, cuts.len());
    let mut row = vec![[0; 2]; q.len()];
    let mut sum = 0;
    for (window, &k) in cuts.windows(2).zip(settings) {
        let [i, j] = [window[0], window[1]];
        assert!(i < j);
        lower(&mut row, k, h);
        sum += row[i..j].iter().map(|x| x[0]).sum::<u64>();
    }
    let lo = sum.saturating_sub(S) / settings.len() as u64;

    let mut calls = 0;
    let m = q.len() as u64 - 1;
    let mut eval = |k: u64| {
        lower(&mut row, k, h);
        calls += 1;
        let covered: u64 = row.iter().zip(q).map(|(x, &v)| x[0].min(v)).sum();
        S - covered
    };
    let allowance = |gap: u64| scale(S, (m * (m - 1) * gap * gap).min(4 * h * h), 4 * h * h, true);
    let mut worst = 0;
    let mut hi = 0;
    if adaptive {
        let mut stack = Vec::with_capacity(18);
        stack.push((0, h, eval(0), eval(h)));
        while let Some((i, j, a, b)) = stack.pop() {
            worst = worst.max(a).max(b);
            let width = j - i;
            // Bound the event's second derivative using the squared score
            // and negative log-likelihood curvature on an interior interval.
            let mut extra = allowance(width);
            if i > 0 && j < h {
                let den = 4 * i * (h - j);
                extra = extra.min(scale(S, (m * width * width).min(den), den, true));
            }
            let bound = (a.max(b) + extra).min(S);
            if width == 1 || bound <= lo + S / 4096 {
                hi = hi.max(bound);
            } else {
                let mid = (i + j) / 2;
                let v = eval(mid);
                stack.push((i, mid, a, v));
                stack.push((mid, j, v, b));
            }
        }
    } else {
        for k in 0..=h {
            worst = worst.max(eval(k));
        }
        hi = (worst + allowance(1)).min(S);
    }
    assert!(lo <= hi);
    (lo, hi, calls)
}
