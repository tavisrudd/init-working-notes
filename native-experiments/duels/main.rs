mod model;
#[path = "../random.rs"]
mod random;
mod study;
mod tree;
use study::*;
#[cfg(test)]
mod tests;
fn main() {
    let trials = std::env::args().nth(1).unwrap().parse().unwrap();
    print!("ratio,method,trials,pairs,calls,squared_calls,depth,tree_success");
    for i in 0..model::N {
        print!(",wins{i}")
    }
    println!();
    for ratio in [1, 8, 64] {
        for (i, name) in METHODS.iter().enumerate() {
            let s = simulate(i, ratio, trials);
            print!(
                "{ratio},{name},{trials},{},{},{},{},{}",
                s.pairs, s.calls, s.squares, s.depth, s.trees
            );
            for x in s.bins {
                print!(",{x}")
            }
            println!()
        }
    }
}
