//! Random matchings on paths and a cycle. Every vertex has at most two
//! incident edges, so the last comparison settles the tournament directly.

struct Draws(u64);

impl Draws {
    fn exponential(&mut self) -> f64 {
        // SplitMix64, using midpoints of equal intervals inside (0, 1).
        let z = super::next(&mut self.0);
        let uniform = ((z >> 12) as f64 + 0.5) / 4_503_599_627_370_496.0;
        -uniform.ln()
    }
}

/// Return the sum of matched weights. Cases 0 through 2 are paths with
/// three edges. Case 3 closes the path with a fourth edge. Both rules
/// use the same draws for each case. An unknown case returns zero.
pub fn trial(case: u32, repeats: u32, baseline: bool) -> u64 {
    let weights: &[u32] = match case {
        0 => &[2, 1, 2],
        1 => &[1, 1, 1],
        2 => &[1, 10, 1],
        3 => &[3, 1, 3, 1],
        _ => return 0,
    };
    let mut draws = Draws(0x739a_163b_8c42_59df ^ u64::from(case));
    let mut total = 0;
    for _ in 0..repeats {
        let mut best = [f64::NEG_INFINITY; 4];
        let mut pick = [usize::MAX; 4];
        for (edge, &weight) in weights.iter().enumerate() {
            // Both endpoints see the same random variable. Negating the
            // clock time makes the earliest clock win a maximum comparison.
            let sample = draws.exponential();
            let score = if baseline {
                -sample / f64::from(weight)
            } else {
                sample * f64::from(weight)
            };
            for vertex in [edge, (edge + 1) % 4] {
                if score > best[vertex] {
                    best[vertex] = score;
                    pick[vertex] = edge;
                }
            }
        }
        for (edge, &weight) in weights.iter().enumerate() {
            if pick[edge] == edge && pick[(edge + 1) % 4] == edge {
                total += u64::from(weight);
            }
        }
    }
    total
}
