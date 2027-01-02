mod fit;
mod oracle;
mod plan;
use oracle::*;
use plan::*;
#[cfg(test)]
mod tests;
fn check(m: &Model, w: usize, surface: &Surface) -> (f64, f64) {
    let mut worst = 0f64;
    let mut gap = 0f64;

    for (axis, list) in [&surface.x, &surface.y].iter().enumerate() {
        let f = |t| {
            if axis == 0 {
                m.exact(t, 0.)
            } else {
                m.exact(0., t)
            }
        };
        for pair in list.windows(2) {
            gap = gap.max(f(pair[0]) - f(pair[1]))
        }
    }
    assert!(gap <= H + 2. * ETA + 1e-12);
    for i in 0..=128 {
        for j in 0..=128 {
            let x = (-(w as f64) * (i as f64 + 0.31) / 128.).exp();
            let y = (-(w as f64) * (j as f64 + 0.72) / 128.).exp();
            if inside(x, y) {
                worst = worst.max((surface.query(x, y) / m.exact(x, y) - 1.).abs());
            }
        }
    }
    assert!(worst <= (2. * gap + ETA) / 0.45 + 1e-12);
    (gap, worst)
}
fn main() {
    println!("case,W,batches,axis,products,calls,full_count,xknots,yknots,gap,error,plan,residual,fitted_error,weights");
    for case in 0..3 {
        for w in [4, 12, 24, 48, 96, 192] {
            let m = Model::new(w, case);
            for s in [2, 3, 4, 0, 6, 7, 8] {
                let surface = Surface::build(&m, w, s);
                let (gap, worst) = check(&m, w, &surface);
                let mut residual = -1.;
                let mut ferr = -1f64;
                let mut weights = String::new();
                if s >= 6 || s == 0 {
                    let sites = m.terms.map(|[a, b, _]| [a, b]);
                    if let Some((q, delta)) = fit::fit(&sites, &surface) {
                        residual = delta;
                        weights = q.map(|v| format!("{v:.16}")).join(" ");
                        for i in 0..=128 {
                            for j in 0..=128 {
                                let x = (-(w as f64) * (i as f64 + 0.31) / 128.).exp();
                                let y = (-(w as f64) * (j as f64 + 0.72) / 128.).exp();
                                if inside(x, y) {
                                    ferr = ferr.max(
                                        (fit::evaluate(&sites, &q, x, y) / m.exact(x, y) - 1.)
                                            .abs(),
                                    )
                                }
                            }
                        }
                        assert!(ferr < 0.1);
                    }
                }
                println!(
                    "{case},{w},{},{},{},{},{},{},{},{gap:.9e},{worst:.9e},{s},{residual:.12e},{ferr:.12e},{weights}",
                    surface.rounds,
                    surface.axis,
                    surface.product,
                    surface.calls(),
                    full_count(w),
                    surface.x.len(),
                    surface.y.len()
                );
            }
        }
    }
}
