mod kernel;
mod model;
use kernel::*;
use model::*;
#[cfg(test)]
mod tests;
fn audit(g: usize, w: usize, sparse: bool, steps: usize) {
    let mut model = Model::fixture(g, w, sparse);
    let q = model.reduce(w).unwrap();
    let mut small = Filter::prepare(&q, sparse);
    let start = initial(g * w);
    let compressed = aggregate(&start, w);
    let inputs = observations(steps);
    for change in ["exact", "transition", "emission"] {
        if change == "transition" {
            model.weights[0] -= TOTAL / 8;
            model.weights[w] += TOTAL / 8;
            assert_eq!(model.reduce(w).err(), Some(Reject::Transition));
        } else if change == "emission" {
            model.weights[0] += TOTAL / 8;
            model.weights[w] -= TOTAL / 8;
            model.emission[0] += 128;
            assert_eq!(model.reduce(w).err(), Some(Reject::Emission));
        }
        let mut full = Filter::prepare(&model, sparse);
        full.a.copy_from_slice(&start);
        small.a.copy_from_slice(&compressed);
        let (mut z, mut tv) = (0f64, 0f64);
        for &obs in &inputs {
            z = z.max((full.step(obs) - small.step(obs)).abs());
            let err = full
                .a
                .chunks_exact(w)
                .zip(&small.a)
                .map(|(block, y)| (block.iter().sum::<f64>() - y).abs())
                .sum::<f64>()
                / 2.;
            tv = tv.max(err);
        }
        let gap = (full.run(&start, &inputs) - small.run(&compressed, &inputs)).abs();
        if change == "exact" {
            assert!(z < 1e-12 && tv < 1e-12 && gap < 1e-8)
        } else {
            assert!(tv > 1e-8)
        }
        println!("{g},{w},{sparse},{change},{steps},{z:.8e},{tv:.8e},{gap:.8e}");
    }
}
fn main() {
    println!("groups,width,sparse,change,steps,predictive_error,posterior_tv,log_likelihood_error");
    for (g, w) in [(6, 4), (24, 4), (96, 4), (96, 16)] {
        for sparse in [false, true] {
            audit(g, w, sparse, 256)
        }
    }
}
