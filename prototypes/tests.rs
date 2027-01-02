use super::*;

#[test]
fn decision_boundaries() {
    assert_eq!(calibration::ranks(32, 39, 10), [0, 0, 0]);
    assert_eq!(calibration::ranks(32, 40, 10), [0, 1, 0]);
    assert_eq!(calibration::ranks(32, 319, 10)[0], 1);
    for (n, k, percent, now, old) in [
        (100, 5, 10, 5, 1),
        (100, 5, 5, 2, 0),
        (1000, 5, 10, 50, 46),
        (4, 4, 40, 1, 1),
    ] {
        assert_eq!(calibration::cv_rank(k, n, percent, false), now);
        assert_eq!(calibration::cv_rank(k, n, percent, true), old);
    }
}

#[test]
fn ordering() {
    for k in [2, 4, 8, 16, 32, 64] {
        for m in [1, 15, 63, 127, 511, 4095, 16383] {
            for percent in [1, 5, 10, 20] {
                let x = run(0, k, m, percent, 0);
                assert_eq!(x, run(0, k, m, percent, 1));
                let old = run(0, k, m, percent, 2);
                assert!(x[0] >= old[0]);
                assert!(old[0] == 0 || x[1] <= old[1]);
            }
        }
    }
    for k in [2, 5, 10, 20] {
        for m in [1, 2, 5, 10, 30, 100, 500] {
            for percent in [1, 5, 10, 20] {
                let x = run(1, k, k * m, percent, 0);
                assert_eq!(x, run(1, k, k * m, percent, 1));
                let old = run(1, k, k * m, percent, 2);
                assert!(x[0] >= old[0]);
                assert!(old[0] == 0 || (x[1] >= old[1] && x[2] <= old[2]));
            }
        }
    }
}

#[test]
fn matching_means() {
    let expected = [
        [17. / 6., 43. / 15.],
        [4. / 3., 4. / 3.],
        [2. / 11. + 2000. / 231., 2. / 11. + 25. / 3.],
        [142. / 35., 136. / 35.],
    ];
    for (case, values) in expected.iter().enumerate() {
        for (mode, &mean) in values.iter().enumerate() {
            let value = run(2, case as u32, 100_000, 0, mode as u32)[0] as f64 / 100_000.;
            assert!(
                (value - mean).abs() < 0.035,
                "case {case} mode {mode} mean {value}"
            );
        }
    }
}

#[test]
fn paired_duels() {
    for n in [2u32, 4, 8, 16, 32] {
        let a = run(3, n, 2048, 0, 0);
        let b = run(3, n, 2048, 0, 1);
        assert_eq!((a[0], a[2]), (b[0], b[2]));
        assert_eq!(b[1], b[0]);
        assert!(a[1] <= a[0]);
        let x = f64::from(n);
        for (value, mean) in [(a[0], (x - 1.).powi(2)), (a[1], x * (x - 1.) / 2.)] {
            assert!((value as f64 / 2048. / mean - 1.).abs() < 0.08);
        }
        assert!((a[2] as f64 / 2048. - 4. / (x + 3.)).abs() < 0.04);
    }
}

#[test]
fn fixed_load_crossings() {
    for denom in [8, 16] {
        let m = 1024;
        for direct in [true, false] {
            let mut sum = 0;
            for index in 0..24 {
                let [empty, hits, total, decision] = overlap::trial(m, denom, 12, direct, index);
                assert!(empty <= u64::from(m) && hits <= total && decision <= 1);
                assert_eq!(
                    total,
                    u64::from(m) * 4096 * (2 * denom as u64 - 1) / denom as u64
                );
                sum += empty;
            }
            let mean = sum as f64 / 24. / f64::from(m);
            assert!((mean - overlap::expectation(m, denom, 12)).abs() < 0.01);
        }
        assert_eq!(overlap::trial(m, denom, 8, false, 0)[0], 0);
    }
}
