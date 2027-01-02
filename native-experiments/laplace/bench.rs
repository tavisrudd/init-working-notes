#[path = "../clock.rs"]
mod clock;
mod fit;
mod oracle;
mod plan;
use oracle::*;
use plan::*;
use std::hint::black_box;
fn build(m: &Model, w: usize, s: usize) -> u64 {
    let surface = Surface::build(black_box(m), w, s);
    let value = surface.query(0.3, 0.5);
    black_box((&surface, surface.rounds, value));
    surface.calls() as u64
}
fn main() {
    clock::header();
    for w in [4, 12, 24, 48, 96, 192] {
        let m = Model::new(w, 0);
        clock::measure(
            &format!("front-{w}"),
            ["two", "three", "four", "binary"],
            1,
            |i| build(&m, w, [6, 7, 8, 0][i]),
        );
        let surface = Surface::build(&m, w, 7);
        let sites = m.terms.map(|[a, b, _]| [a, b]);
        clock::measure(
            &format!("fit-{w}"),
            ["fit_and_validate"],
            surface.calls(),
            |_| {
                let (q, d) = fit::fit(black_box(&sites), black_box(&surface)).unwrap();
                black_box(q);
                d.to_bits()
            },
        );
        if w <= 24 {
            assert_eq!(build(&m, w, 1), full_count(w) as u64);
            clock::measure(&format!("base-{w}"), ["one", "two", "front"], 1, |i| {
                build(&m, w, [1, 2, 6][i])
            });
        }
    }
}
