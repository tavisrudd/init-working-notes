use super::*;
use graph::Link;
#[test]
fn compare_cuts_to_explicit_deletions() {
    for k in 1..=2 {
        let g = Market::generate(4, 10, k, 127);
        for x in 0..=g.all() {
            assert_eq!(g.survives(x), g.check_losses(x))
        }
    }
}
#[test]
fn bridge_forces_failure() {
    let g = Market::new(
        3,
        vec![
            Link {
                a: 0,
                b: 1,
                cost: 3,
            },
            Link {
                a: 1,
                b: 2,
                cost: 4,
            },
        ],
        1,
    );
    assert!(solve(&g).is_none());
    assert!(enumerate(&g).is_none())
}
#[test]
fn all_small_optima() {
    for k in 1..=2 {
        for s in 0..64 {
            let g = Market::generate(6, 13, k, s);
            let r = solve(&g).unwrap();
            assert_eq!(Some(r.price), enumerate(&g));
            assert!(g.check_losses(r.best))
        }
    }
}
