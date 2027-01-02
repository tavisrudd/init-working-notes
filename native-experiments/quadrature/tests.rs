use super::*;
#[test]
fn compare_all_deletions() {
    for n in 4..=12 {
        let mut x = vec![0; n];
        sample(&mut x, n as u64);
        x.sort_unstable();
        for h in 0..n - 1 {
            let mut best = 0;
            for mask in 0u32..1 << n {
                if mask.count_ones() as usize != h {
                    continue;
                }
                let kept: Vec<_> = (0..n)
                    .filter(|i| mask >> i & 1 == 0)
                    .map(|i| x[i])
                    .collect();
                best = best.max(largest(&kept, 0).length);
            }
            let arc = largest(&x, h);
            let mut kept = vec![0; n - h];
            survivors(&x, arc, &mut kept);
            kept.sort_unstable();
            assert_eq!(arc.length, best);
            assert_eq!(largest(&kept, 0).length, best);
        }
    }
}
#[test]
fn moved_pentagon() {
    let mut nodes: Vec<_> = (0..5).map(|i| TURN * i / 5).collect();
    let mut w = Work::new(5, 3);
    assert!(w.solve(&nodes).is_some());
    nodes[0] += TURN / 32;
    assert!(!largest(&nodes, 0).fails(3));
    assert!(w.solve(&nodes).is_none());
    assert!(!Arc {
        start: 0,
        length: TURN / 4
    }
    .fails(3));
    assert!(Arc {
        start: 0,
        length: TURN / 4 + 1
    }
    .fails(3));
}
#[test]
fn check_modes_independently() {
    let mut data = vec![0; 512];
    sample(&mut data, 7712);
    data.sort_unstable();
    let mut work = Work::new(data.len(), 16);
    assert!(work.solve(&data).is_some());
    for j in 0..=16 {
        let (mut s, mut c) = (0., 0.);
        for (&x, &v) in data.iter().zip(&work.weights) {
            let (a, b) = (std::f64::consts::TAU * j as f64 * x as f64 / TURN as f64).sin_cos();
            s += a * v;
            c += b * v;
        }
        assert!(s.abs() < 1e-10 && (c - f64::from(j == 0)).abs() < 1e-10)
    }
}
