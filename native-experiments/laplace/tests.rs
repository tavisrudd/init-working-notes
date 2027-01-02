use super::*;
#[test]
fn materialized_grid() {
    for w in [1, 4, 8] {
        let model = Model::new(w, 0);
        let surface = Surface::build(&model, w, 1);
        assert_eq!(surface.calls(), full_count(w));
        check(&model, w, &surface);
        assert_eq!(surface.query(0., 0.), 1.);
        assert_eq!(surface.query(1., 0.), model.observe(1., 0.));
        assert_eq!(surface.query(0., 1.), model.observe(0., 1.));
    }
}
#[test]
fn endpoints_and_nonuniform_points() {
    for w in [4, 24, 192] {
        let m = Model::new(w, 2);
        for s in [0, 6, 7, 8] {
            let surface = Surface::build(&m, w, s);
            check(&m, w, &surface);
            for i in 0..=512 {
                let x = i as f64 / 512.;
                for y in [0., (1. - x) / 3., 1. - x] {
                    assert!((surface.query(x, y) / m.exact(x, y) - 1.).abs() < 0.1)
                }
            }
        }
    }
}
#[test]
fn axial_aliasing() {
    let a = Model::new(24, 0);
    let b = Model::new(24, 1);
    let mut difference = 0f64;
    for t in mesh(24) {
        assert!((a.exact(t, 0.) - b.exact(t, 0.)).abs() < 1e-12);
        assert!((a.exact(0., t) - b.exact(0., t)).abs() < 1e-12);
        if t <= 0.5 {
            difference = difference.max((a.exact(t, t) - b.exact(t, t)).abs())
        }
    }
    assert!(difference > 0.15)
}
#[test]
fn disclosed_rates_only() {
    let mut m = Model::new(24, 1);
    m.terms[0][2] = 0.04;
    m.terms[1][2] = 0.18;
    let s = Surface::build(&m, 24, 7);
    let sites = m.terms.map(|[a, b, _]| [a, b]);
    let (v, delta) = fit::fit(&sites, &s).unwrap();
    assert!((v[0] - 0.04).abs() < 0.01 && delta <= 2. * ETA);
    assert!(fit::fit(&[[1., 2.]; 5], &s).is_none())
}
