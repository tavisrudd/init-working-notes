use super::oracle::*;
use super::plan::Surface;
pub type Sites = [[f64; 2]; 5];
fn design(sites: &Sites, x: f64, y: f64) -> [f64; 5] {
    sites.map(|[a, b]| (-(x * a + y * b)).exp_m1())
}
pub fn evaluate(sites: &Sites, w: &[f64; 5], x: f64, y: f64) -> f64 {
    1. + design(sites, x, y)
        .iter()
        .zip(w)
        .map(|(&a, &b)| a * b)
        .sum::<f64>()
}
// Eliminate the atom at zero using the unit sum constraint. Accept the
// least-squares candidate only after checking all measured grid values.
pub fn fit(sites: &Sites, s: &Surface) -> Option<([f64; 5], f64)> {
    let mut aug = [[0.; 6]; 5];
    for (x, y, z) in s.samples() {
        let v = design(sites, x, y);
        for i in 0..5 {
            for j in 0..5 {
                aug[i][j] = v[i].mul_add(v[j], aug[i][j])
            }
            aug[i][5] = v[i].mul_add(z - 1., aug[i][5]);
        }
    }
    for i in 0..5 {
        let pivot = (i..5).max_by(|&a, &b| aug[a][i].abs().total_cmp(&aug[b][i].abs()))?;
        aug.swap(i, pivot);
        let d = aug[i][i];
        if d.abs() < 1e-12 {
            return None;
        }
        for x in &mut aug[i] {
            *x /= d
        }
        let basis = aug[i];
        for (j, row) in aug.iter_mut().enumerate() {
            if j == i {
                continue;
            }
            let h = row[i];
            for k in i..=5 {
                row[k] -= h * basis[k]
            }
        }
    }
    let weights = aug.map(|r| r[5]);
    if !weights.iter().all(|&v| v >= 0. && v.is_finite()) || weights.iter().sum::<f64>() > 1. {
        return None;
    }
    let mut residual = 0f64;
    for (x, y, z) in s.samples() {
        residual = residual.max((z - evaluate(sites, &weights, x, y)).abs());
    }
    (residual <= 2. * ETA).then_some((weights, residual))
}
