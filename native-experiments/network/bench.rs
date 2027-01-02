#[path = "../clock.rs"]
mod clock;
mod graph;
#[allow(dead_code)]
#[path = "../random.rs"]
mod random;
mod solve;
use graph::Market;
use solve::*;
fn main() {
    clock::header();
    for (n, m) in [(5, 12), (6, 16), (7, 20), (8, 24), (9, 28), (10, 32)] {
        for k in 1..=2 {
            let tag = format!("links-{n}-{m}-{k}");
            let run = |i| {
                (0..16)
                    .map(|seed| {
                        let g = Market::generate(n, m, k, seed);
                        (match i {
                            0 => {
                                let r = solve(&g).unwrap();
                                std::hint::black_box((r.visits, r.best));
                                r.price
                            }
                            1 => g.cost(g.greedy().unwrap()),
                            2 => enumerate(&g).unwrap(),
                            _ => unreachable!(),
                        }) as u64
                    })
                    .sum()
            };
            let g = Market::generate(n, m, k, 0);
            assert!(g.check_losses(solve(&g).unwrap().best));
            if m <= 20 {
                clock::measure(&tag, ["search", "reverse_delete", "exhaustive"], 16, run)
            } else {
                clock::measure(&tag, ["search", "reverse_delete"], 16, run)
            }
        }
    }
}
