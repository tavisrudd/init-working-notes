use super::*;
#[test]
fn eight_unit_example() {
    let d = Design::new(8);
    assert_eq!(d.full, 70);
    assert_eq!(d.balanced, 36);
    assert_eq!(d.tail(4, 1), 0);
    assert_eq!(risks(&d, 5), [0, 10, 0]);
}
#[test]
fn all_assignments() {
    for n in [4, 8, 12, 16] {
        let d = Design::new(n);
        let old = (1u32 << d.k) - 1;
        let splits: Vec<_> = (0u32..1 << n)
            .filter(|v| v.count_ones() as usize == d.k)
            .collect();
        assert_eq!(splits.len() as u128, d.full);
        for x in 0..=d.k {
            for y in 0..=d.k {
                let responses = ((1u32 << x) - 1) | (((1u32 << y) - 1) << d.k);
                let (mut all, mut balanced) = (0, 0);
                for &s in &splits {
                    let count = (s & responses).count_ones() as usize;
                    if (2 * count).abs_diff(x + y) >= x.abs_diff(y) {
                        all += 1;
                        if (s & old).count_ones() as usize == d.k / 2 {
                            balanced += 1
                        }
                    }
                }
                assert_eq!(d.tail(x, y), balanced);
                assert_eq!(d.all_tail(x, y), all);
            }
        }
    }
}
