use super::*;
#[test]
fn invalid_denominator_is_counted() {
    assert_eq!(Fourier::<1>::new(64).query([1.]), None)
}
#[test]
fn histories() {
    check::<1>(64, false);
    check::<2>(64, true)
}
#[test]
fn singleton_and_capacity() {
    for eps in [1e-2, 1e-4, 1e-6] {
        let mut m = Summary::new::<2>(eps);
        assert!(m.scales.iter().all(|s| s * 131072. < i64::MAX as f64));
        for key in grid::<2>() {
            let item = Item {
                key,
                value: -0.9511,
            };
            m.edit(item, 1);
            for q in [[0., 0.], [1., 0.], [-1., 0.], [0., -1.], [0.6, 0.8]] {
                assert!((m.query(q) - item.value).abs() <= m.bound)
            }
            m.edit(item, -1);
            assert!(m.rows.iter().all(|a| *a == [0; 2]));
        }
    }
}
#[test]
fn tiled_queries_vs_direct() {
    for skew in [false, true] {
        let trace = Trace::<2>::new(4096, 512, skew);
        let packed_items: Vec<_> = trace.end.iter().copied().map(Packed::from).collect();
        for q in grid::<2>() {
            let y = tile(&packed_items, &[q; 16]) / 16.;
            assert!((y - packed(&packed_items, q)).abs() < 4e-8);
        }
    }
}
