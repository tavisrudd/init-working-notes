use super::*;
#[test]
fn exact_small_example() {
    let mut b = Blocks::new(3);
    let (r, _) = radius(&mut b, true);
    assert!((r - 7. / 12.).abs() < 1e-14);
    let a = prefixes(&mut b, r);
    let q = center(&b, &a);
    for (x, y) in q.into_iter().zip([5., 1., 1., 5.]) {
        assert!((x - y / 12.).abs() < 1e-13)
    }
}
#[test]
fn cross_check_search_and_envelopes() {
    for m in (1..=56).chain([128, 256, 512, 1024]) {
        let mut b = Blocks::new(m);
        let (r, cuts) = radius(&mut b, true);
        let expected = radius(&mut b, false).0;
        assert!((r - expected).abs() < 1e-10);
        let a = prefixes(&mut b, r);
        for j in 1..=m + 1 {
            let best = (0..j).map(|i| a[i] + b.weight(i, j) - r).fold(0., f64::max);
            assert!((a[j] - best).abs() < 1e-10);
        }
        let q = law(&center(&b, &a));
        let h = (32 * m as u64).max(1024);
        let settings: Vec<_> = cuts
            .windows(2)
            .map(|w| (b.peak(w[0], w[1]) * h as f64).round() as u64)
            .collect();
        let (lo, hi, count) = check(&q, &cuts, &settings, h, true);
        assert!(lo as f64 / S as f64 <= r + 1e-11 && hi as f64 / S as f64 >= r - 1e-11);
        assert!(count <= h + 1);
        let (l2, u2, _) = check(&q, &cuts, &settings, h, false);
        assert_eq!(lo, l2);
        assert_eq!(q.iter().rev().copied().collect::<Vec<_>>(), q);
        // The uniform certificate adds the same known allowance at each row.
        // Its largest row must also lie within the adaptive bracket.
        let grid_allowance =
            (S as u128 * m as u128 * (m - 1) as u128).div_ceil(4 * h as u128 * h as u128);
        assert!(u2 - grid_allowance as u64 <= hi);
        assert!(hi - lo <= S / 4096);
    }
}
#[test]
fn exact_binomial_grid() {
    for m in 1..=16 {
        let mut row = vec![[0; 2]; m + 1];
        for k in 0..=8 {
            lower(&mut row, k, 8);
            let mut c = 1u128;
            for (i, x) in row.iter().enumerate() {
                let p = c * (k as u128).pow(i as u32) * ((8 - k) as u128).pow((m - i) as u32);
                let exact = p * (S as u128) / 8u128.pow(m as u32);
                assert!(x[0] as u128 <= exact && exact - x[0] as u128 <= 64);
                c = c * (m - i) as u128 / (i + 1) as u128;
            }
        }
    }
}

#[test]
fn reuse_or_reject_short_workspace() {
    let mut b = Blocks::new(128);
    let mut short = Search::new(b.n, 1);
    assert!(short.solve(&mut b, true).is_none());
    let mut work = Search::new(b.n, 24);
    let expected = radius(&mut b, false);
    for fast in [true, false, true] {
        let (r, path) = work.solve(&mut b, fast).unwrap();
        assert_eq!(path, expected.1);
        assert_eq!(r, expected.0);
    }
}
