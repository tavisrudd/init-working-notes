use super::graph::Market;
pub struct ResultSet {
    pub best: u64,
    pub price: u32,
    pub visits: u64,
}
pub fn solve(g: &Market) -> Option<ResultSet> {
    let best = g.greedy()?;
    let mut result = ResultSet {
        best,
        price: g.cost(best),
        visits: 0,
    };
    search(g, &mut result, 0, g.all(), 0);
    Some(result)
}
fn search(g: &Market, out: &mut ResultSet, chosen: u64, free: u64, cost: u32) {
    out.visits += 1;
    if cost >= out.price {
        return;
    }
    let mut branch = 0u64;
    let mut slack = u32::MAX;
    let mut bound = cost;
    let mut used = 0u64;
    for &cut in &g.cuts {
        let covered = (cut & chosen).count_ones();
        if covered >= g.need {
            continue;
        }
        let unmet = g.need - covered;
        let choices = cut & free;
        let left = choices.count_ones();
        if left < unmet {
            return;
        }
        if left == unmet {
            search(
                g,
                out,
                chosen | choices,
                free ^ choices,
                cost + g.cost(choices),
            );
            return;
        }
        if left - unmet < slack {
            slack = left - unmet;
            branch = choices;
        }
        // Only add independent lower bounds when no available link
        // could serve two of the charged cuts.
        if used & choices == 0 {
            used |= choices;
            let mut x = choices;
            for _ in 0..unmet {
                bound += g.links[x.trailing_zeros() as usize].cost;
                x &= x - 1;
            }
            if bound >= out.price {
                return;
            }
        }
    }
    if branch == 0 {
        out.best = chosen;
        out.price = cost;
        return;
    }
    let i = branch.trailing_zeros() as usize;
    let bit = 1u64 << i;
    search(g, out, chosen | bit, free ^ bit, cost + g.links[i].cost);
    search(g, out, chosen, free ^ bit, cost)
}
pub fn enumerate(g: &Market) -> Option<u32> {
    let mut best = u32::MAX;
    for x in 0..=g.all() {
        if g.survives(x) {
            best = best.min(g.cost(x))
        }
    }
    (best < u32::MAX).then_some(best)
}
