use super::*;
#[test]
fn model_mass() {
    for pair in CASES {
        for p in pair {
            for i in 0..2 {
                assert_eq!(p[0][i].iter().sum::<u64>() + p[1][i].iter().sum::<u64>(), 8);
            }
        }
        for k in 0..=12 {
            let v = vectors::<false>(&pair, k);
            for c in [0, 2] {
                assert_eq!(
                    v.iter().map(|x| x[c] + x[c + 1]).sum::<u64>(),
                    2 * 8u64.pow(k as u32)
                )
            }
        }
    }
}
#[test]
fn all_cuts_small() {
    for pair in CASES {
        let mut prev = u128::MAX;
        for n in 0..=14 {
            let reference = full(&pair, n);
            assert!(reference <= prev);
            prev = reference * 8;
            for cut in 0..=n {
                assert_eq!(split_at(&pair, n, cut).0, reference)
            }
        }
    }
}
#[test]
fn identical_and_reversed() {
    for pair in CASES {
        let same = [pair[0]; 2];
        assert_eq!(overlap(&same, 16).0, 2u128 << 48);
        assert_eq!(overlap(&[pair[1], pair[0]], 16).0, overlap(&pair, 16).0)
    }
}
