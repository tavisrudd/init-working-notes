#[path = "../clock.rs"]
mod clock;
mod kernel;
mod model;
use kernel::*;
use model::*;
use std::hint::black_box;
fn one(g: usize, w: usize, sparse: bool, steps: usize) {
    let model = Model::fixture(g, w, sparse);
    let q = model.reduce(w).unwrap();
    let start = initial(g * w);
    let compressed = aggregate(&start, w);
    let inputs = observations(steps);
    let name = format!("{}-{}-{}", if sparse { "csr" } else { "dense" }, g * w, g);
    let mut full = Filter::prepare(&model, sparse);
    let mut small = Filter::prepare(&q, sparse);
    let a = full.run(&start, &inputs);
    let b = small.run(&compressed, &inputs);
    assert!((a - b).abs() < 1e-7);
    clock::measure(
        &format!("ready-{name}-{steps}"),
        ["full", "reduced"],
        steps,
        |i| {
            let score = if i == 0 {
                full.run(black_box(&start), black_box(&inputs))
            } else {
                small.run(black_box(&compressed), black_box(&inputs))
            };
            score.to_bits()
        },
    );
    clock::measure(
        &format!("cold-{name}-{steps}"),
        ["full", "reduced"],
        steps,
        |i| {
            let data = black_box(&model);
            let score = if i == 0 {
                Filter::prepare(data, sparse).run(black_box(&start), black_box(&inputs))
            } else {
                let q = data.reduce(w).unwrap();
                Filter::prepare(&q, sparse)
                    .run(&aggregate(black_box(&start), w), black_box(&inputs))
            };
            score.to_bits()
        },
    );
}
fn main() {
    clock::header();
    for (g, w, steps) in [(6, 4, 65536), (24, 4, 16384), (96, 4, 1024), (96, 16, 64)] {
        one(g, w, false, steps);
        one(g, w, true, 16384);
    }
    for steps in [1, 4, 16, 64] {
        one(96, 4, false, steps)
    }
}
