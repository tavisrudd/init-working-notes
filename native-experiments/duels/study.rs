use super::{model::*, tree::*};
pub const METHODS: [&str; 4] = ["all", "skip", "race", "fit"];
pub struct Summary {
    pub bins: [u64; N],
    pub pairs: u64,
    pub calls: u64,
    pub squares: u64,
    pub depth: usize,
    pub trees: usize,
}
pub fn simulate(method: usize, ratio: u64, trials: usize) -> Summary {
    let mut result = Summary {
        bins: [0; N],
        pairs: 0,
        calls: 0,
        squares: 0,
        depth: 0,
        trees: 0,
    };
    for rep in 0..trials {
        let mut q = Oracle::new(
            0xdeff2290ee + ((method as u64) << 50) + (ratio << 32) + rep as u64,
            ratio,
        );
        let winner = match method {
            0 => consensus::<false>(&mut q),
            1 => consensus::<true>(&mut q),
            2 => {
                let (winner, depth, tree) = race(&mut q);
                result.depth = result.depth.max(depth);
                result.trees += usize::from(tree);
                winner
            }
            3 => fitted(&mut q),
            _ => unreachable!(),
        };
        result.bins[winner] += 1;
        result.calls += q.calls;
        result.squares += q.calls * q.calls;
        result.pairs += q.pairs;
    }
    result
}
