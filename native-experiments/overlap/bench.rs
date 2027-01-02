#[path = "../clock.rs"]
mod clock;
mod layout;
mod profile;
#[allow(dead_code)]
#[path = "../random.rs"]
mod random;
use layout::*;
use profile::*;
use random::Random;
use std::hint::black_box;
fn merge(dst: &mut [u8], src: &[u8]) {
    for (a, &b) in dst.iter_mut().zip(src) {
        *a = (*a).max(b)
    }
}
#[inline]
fn split_index(x: u64, h: usize) -> u8 {
    // Top 52 bits give the same midpoint as lookup(). The final level absorbs
    // all points smaller than 2^-39, in h equal subintervals.
    let k = (x.leading_zeros() as usize).min(39);
    let v = if k == 39 { x << k } else { x << (k + 1) };
    let sub = (((v as u128) * (h as u128)) >> 64) as usize;
    (h * (k + 1) - sub) as u8
}
fn ingest<const M: usize>(q: &Layout, keys: &[(u64, u64)], out: &mut [u8]) {
    let mask = out.len() - 1;
    out.fill(0);
    for &(index, rank) in keys {
        let x = (rank & (!0 << 12)) | 2048;
        let value = match M {
            0 => q.quantize(x as f64 * (1. / 18446744073709551616.)),
            1 => (x.leading_zeros() + 1) as u8,
            _ => split_index(x, q.h),
        };
        let bin = &mut out[index as usize & mask];
        *bin = (*bin).max(value);
    }
}
fn throughput() {
    let mut rng = Random(2324559);
    let split = Layout::new(8, "split");
    let binary = Layout::new(8, "binary");
    let geom = Layout::new(8, "geometric");
    let keys = (0..1 << 22)
        .map(|_| (rng.next(), rng.next()))
        .collect::<Vec<_>>();
    for m in [1024, 16384, 1 << 20] {
        let mut dst = vec![0; m];
        let mut reference = vec![0; m];
        ingest::<0>(&split, &keys, &mut reference);
        ingest::<2>(&split, &keys, &mut dst);
        assert_eq!(dst, reference);
        ingest::<0>(&binary, &keys, &mut reference);
        ingest::<1>(&binary, &keys, &mut dst);
        assert_eq!(dst, reference);
        clock::measure(
            &format!("update-{m}"),
            ["binary", "split", "geometric", "split_lookup"],
            keys.len(),
            |i| {
                let input = black_box(&keys);
                match i {
                    0 => ingest::<1>(&binary, input, &mut dst),
                    1 => ingest::<2>(&split, input, &mut dst),
                    2 => ingest::<0>(&geom, input, &mut dst),
                    _ => ingest::<0>(&split, input, &mut dst),
                };
                black_box(&dst).iter().map(|&x| x as u64).sum()
            },
        );
    }
    let mut left = vec![0; 1 << 24];
    let mut right = left.clone();
    for (a, b) in left.iter_mut().zip(&mut right) {
        *a = rng.below(241) as u8;
        *b = rng.below(241) as u8;
    }
    let mut dst = left.clone();
    clock::measure("merge", ["byte_max"], left.len(), |_| {
        dst.copy_from_slice(black_box(&left));
        merge(&mut dst, black_box(&right));
        black_box(&dst)[700] as u64
    });
    assert!(left
        .iter()
        .zip(right)
        .zip(dst)
        .all(|((&a, b), x)| x == a.max(b)));
}
fn main() {
    clock::header();
    throughput();
    let mut rng = Random(568287);
    let q = Layout::new(8, "split");
    for m in [1024, 4096, 16384, 65536] {
        let mut data = vec![(vec![0; m], vec![0; m]); 128];
        for (i, (l, r)) in data.iter_mut().enumerate() {
            let t = R * (1 + i % 2) as f64;
            let rate = 2f64.powi((i % 21) as i32);
            for (x, y) in l.iter_mut().zip(r) {
                let s = -rng.open().ln() / (rate * t);
                *x = q.quantize(s.min(-rng.open().ln() / (rate * (1. - t))));
                *y = q.quantize(s.min(-rng.open().ln() / (rate * (1. - t))));
            }
        }
        clock::measure(
            &format!("classify-{m}"),
            ["weighted", "profile", "plugin"],
            data.len(),
            |i| {
                black_box(&data)
                    .iter()
                    .enumerate()
                    .map(|(k, (l, r))| {
                        let high = if i == 0 {
                            q.tie(l, r)
                        } else if i == 2 {
                            Counts::new(&q, l, r).plug_in()
                        } else {
                            Counts::new(&q, l, r).decision()
                        };
                        u64::from(high != (k % 2 == 1))
                    })
                    .sum()
            },
        );
    }
}
#[test]
fn direct_marks() {
    let mut rng = Random(77);
    for b in 6..=8 {
        let q = Layout::new(b, "split");
        for shift in 0..=52 {
            for _ in 0..2048 {
                let x = ((rng.next() >> shift) & (!0 << 12)) | 2048;
                assert_eq!(
                    split_index(x, q.h),
                    q.quantize(x as f64 * (1. / 18446744073709551616.))
                );
            }
        }
    }
}
