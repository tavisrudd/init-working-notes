#[path = "../clock.rs"]
mod clock;
mod model;
#[path = "../random.rs"]
mod random;
mod study;
mod tree;
use study::*;
fn main() {
    clock::header();
    for ratio in [1, 8, 64] {
        clock::measure(&format!("strength-{ratio}"), METHODS, 256, |i| {
            let s = simulate(i, ratio, 256);
            std::hint::black_box(&s);
            s.calls
        });
    }
}
