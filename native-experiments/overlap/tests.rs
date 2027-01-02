use super::*;

#[test]
fn probabilities_match_joint_cdf() {
    for bits in 4..=8 {
        for name in ["split", "binary", "geometric"] {
            if name == "split" && bits < 6 {
                continue;
            }
            let q = Layout::new(bits, name);
            assert!(q.last < 1 << bits);
            assert_eq!(q.tail[0], 1.);
            assert_eq!(q.tail[q.last], 0.);
            for j in 1..=q.last {
                assert!(q.tail[j - 1] > q.tail[j]);
                assert_eq!(q.quantize((q.tail[j - 1] + q.tail[j]) * 0.5), j as u8);
            }
            for (lambda, t) in [(1., R), (37., 2. * R), (1048576., R)] {
                let cdf = |i: usize, j: usize| {
                    let (a, b) = (q.tail[i], q.tail[j]);
                    (-lambda * (a + b - t * a.min(b))).exp()
                };
                let mut sum = 0.;
                for i in 0..=q.last {
                    for j in 0..=q.last {
                        let mut mass = cdf(i, j);
                        if i > 0 {
                            mass -= cdf(i - 1, j)
                        }
                        if j > 0 {
                            mass -= cdf(i, j - 1)
                        }
                        if i > 0 && j > 0 {
                            mass += cdf(i - 1, j - 1)
                        }
                        let p = Counts::new(&q, &[i as u8], &[j as u8])
                            .score(t, lambda)
                            .exp();
                        assert!((mass - p).abs() < 2e-14);
                        sum += p;
                    }
                }
                assert!((sum - 1.).abs() < 1e-11)
            }
        }
    }
}

#[test]
fn profile_brackets_dense_grid() {
    for name in ["split", "binary", "geometric"] {
        let q = Layout::new(8, name);
        let mut rng = Random(9239402);
        for lambda in [1., 2.4, 57., 65000., 1048576.] {
            let mut draw = || {
                (0..1024)
                    .map(|_| q.quantize(-rng.open().ln() / lambda))
                    .collect::<Vec<u8>>()
            };
            let c = Counts::new(&q, &draw(), &draw());
            for t in [R, 2. * R] {
                let p = c.profile(t);
                for k in 0..=1024 {
                    assert!(c.score(t, (20. * k as f64 / 1024.).exp2()) <= p + 1e-6);
                }
            }
        }
    }
}

#[test]
fn tie_clipping_and_splits() {
    for bits in 6..=8 {
        let q = Layout::new(bits, "split");
        for m in 1023..=1025 {
            let mut a = vec![0; m];
            assert!(!q.tie(&a, &a));
            let k = 2 * ((m + 1) / 3);
            a[k..].fill(q.h as u8);
            assert!(q.tie(&a, &a));
            a.fill(q.last as u8);
            assert!(q.tie(&a, &a));
            assert!(!q.tie(&a, &vec![0; m]));
        }
        let final_mass = q.tail[q.last - 1];
        assert!((final_mass * q.h as f64 * 2f64.powi(39) - 1.).abs() < 1e-14);
    }
}
#[test]
fn marginal_rate_handles_endpoint_arrays() {
    let q = Layout::new(8, "split");
    let full = vec![q.last as u8; 1024];
    let empty = vec![0; 1024];
    assert_eq!(Counts::new(&q, &empty, &empty).rate(), 1.);
    assert_eq!(Counts::new(&q, &full, &full).rate(), 1048576.);
    let mut rng = Random(1598);
    for rate in [1., 2., 500., 25000., 1048576.] {
        let a: Vec<_> = (0..65536)
            .map(|_| q.quantize(-rng.open().ln() / rate))
            .collect();
        let stats = Counts::new(&q, &a, &a);
        assert!((stats.rate() / rate - 1.).abs() < 0.02);
        assert!(stats.plug_in());
    }
}
