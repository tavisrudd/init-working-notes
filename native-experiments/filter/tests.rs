use super::*;
#[test]
fn gate_detects_one_unit() {
    let mut m = Model::fixture(6, 4, false);
    assert_eq!(m.reduce(0).err(), Some(Reject::Shape));
    assert_eq!(m.reduce(5).err(), Some(Reject::Shape));
    m.weights[0] -= 1;
    assert_eq!(m.reduce(4).err(), Some(Reject::Mass));
    m.weights[1] += 1; // moving mass inside the block is valid
    assert!(m.reduce(4).is_ok());
    m.weights[1] -= 1;
    m.weights[4] += 1;
    assert_eq!(m.reduce(4).err(), Some(Reject::Transition));
    m.weights[4] -= 1;
    m.weights[0] += 1;
    m.emission[3] += 1;
    assert_eq!(m.reduce(4).err(), Some(Reject::Emission));
}
#[test]
fn every_pure_state_and_short_word() {
    let m = Model::fixture(6, 4, false);
    let q = m.reduce(4).unwrap();
    let mut small = Filter::prepare(&q, false);
    let mut full = Filter::prepare(&m, true);
    let mut initial = vec![0.; 24];
    for j in 0..24 {
        initial.fill(0.);
        initial[j] = 1.;
        for word in 0..256 {
            let obs: [bool; 8] = std::array::from_fn(|i| word & (1 << i) != 0);
            let a = full.run(&initial, &obs);
            let b = small.run(&aggregate(&initial, 4), &obs);
            assert!((a - b).abs() < 1e-12);
            for (x, y) in aggregate(&full.a, 4).iter().zip(&small.a) {
                assert!((x - y).abs() < 1e-12)
            }
        }
    }
}
#[test]
fn sparse_and_dense_match() {
    for sparse in [false, true] {
        let m = Model::fixture(24, 4, sparse);
        let mut a = Filter::prepare(&m, false);
        let mut b = Filter::prepare(&m, true);
        let obs = observations(512);
        let start = initial(m.n);
        assert_eq!(a.run(&start, &obs), b.run(&start, &obs));
        assert_eq!(a.a, b.a)
    }
}
