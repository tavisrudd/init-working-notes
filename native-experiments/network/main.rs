mod graph;
#[allow(dead_code)]
#[path = "../random.rs"]
mod random;
mod solve;
use graph::Market;
use solve::*;
#[cfg(test)]
mod tests;
fn main() {
    println!("vertices,links,losses,seed,optimum,greedy,visits,mask,edges");
    for (n, m) in [(5, 12), (6, 16), (7, 20), (8, 24), (9, 28), (10, 32)] {
        for k in 1..=2 {
            for seed in 0..16 {
                let g = Market::generate(n, m, k, seed);
                let result = solve(&g).unwrap();
                assert!(g.check_losses(result.best));
                assert_eq!(result.price, g.cost(result.best));
                if m <= 20 {
                    assert_eq!(Some(result.price), enumerate(&g))
                }
                print!(
                    "{n},{m},{k},{seed},{},{},{},{},",
                    result.price,
                    g.cost(g.greedy().unwrap()),
                    result.visits,
                    result.best
                );
                for (i, l) in g.links.iter().enumerate() {
                    if i != 0 {
                        print!(" ")
                    }
                    print!("{}-{}-{}", l.a, l.b, l.cost);
                }
                println!();
            }
        }
    }
}
