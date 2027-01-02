use super::*;
fn close(a: f64, b: f64, t: f64) {
    assert!((a - b).abs() <= t, "{a} versus {b}")
}
#[test]
fn uniform() {
    let s = Experiment::default();
    close(s.a.information(), 2f64.ln() - 0.5, 1e-14);
    for d in [0., 0.01, 0.33, 1.] {
        let p = s.posterior(d).unwrap();
        close(p.better, 0.5 * (1. - d).powi(2), 1e-14);
        close(p.equivalent, 2. * d - d * d, 1e-14);
        close(p.log_bf, 0., 1e-14);
    }
}
#[test]
fn predict() {
    let mut s = Experiment::default();
    let mut log_odds = 0.;
    for i in 0..30000 {
        let y = i % 5 == 0 || i % 11 == 0;
        let arm = if i % 3 == 0 { Arm::A } else { Arm::B };
        let pooled = (s.a.wins + s.b.wins + 1) as f64 / (i + 2) as f64;
        log_odds += s.observe(arm, y).unwrap() - if y { pooled } else { 1. - pooled }.ln();
        if i % 100 == 0 {
            close(s.log_bf(), log_odds, 1e-8);
        }
    }
}
#[test]
fn guards() {
    assert!(Counts::new(2, 1).is_err());
    let mut s = Experiment::new(Counts::new(5, MAX_TRIALS).unwrap(), Counts::default());
    assert!(s.observe(Arm::A, true).is_err());
    assert_eq!(s.a.wins, 5);
    for d in [-0.1, 1.1, f64::NAN] {
        assert!(s.posterior(d).is_err())
    }
}
#[test]
fn gate_and_sampling() {
    for (a, b, gate) in [
        (17, 3, true),
        (16, 4, false),
        (17, 2, false),
        (3, 17, true),
        (5000, 5000, false),
    ] {
        let s = Experiment::new(
            Counts::new(a / 3, a).unwrap(),
            Counts::new(b / 4, b).unwrap(),
        );
        let p = s.posterior(0.08).unwrap();
        assert_eq!(p.gated, gate);
        for policy in [Policy::Thompson, Policy::PracticalTies, Policy::TrafficGate] {
            let mut rng = Allocator::new(4817);
            let count = (0..50000)
                .filter(|_| rng.choose(s, 0.08, policy).unwrap() == Arm::B)
                .count();
            close(count as f64 / 50000., p.probability_b(policy), 0.009);
        }
    }
}
