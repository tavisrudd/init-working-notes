use super::blocks::Blocks;
struct Layer<'a> {
    b: &'a mut Blocks,
    prev: &'a [f64],
    next: &'a mut [f64],
    cuts: &'a mut [u16],
}
impl Layer<'_> {
    fn best(&mut self, j: usize, min: usize, max: usize) -> usize {
        let mut chosen = min;
        let mut best = f64::NEG_INFINITY;
        for i in min..=max.min(j - 1) {
            let value = self.prev[i] + self.b.weight(i, j);
            if value >= best {
                best = value;
                chosen = i
            }
        }
        self.next[j] = best;
        self.cuts[j] = chosen as u16;
        chosen
    }
    fn divide(&mut self, left: usize, right: usize, min: usize, max: usize) {
        if left > right {
            return;
        }
        let mid = (left + right) / 2;
        let i = self.best(mid, min, max);
        self.divide(left, mid - 1, min, i);
        self.divide(mid + 1, right, i, max);
    }
}
// The block table limits n to 1025. Each row holds u16 predecessors.
// Caller supplies a layer budget. A short buffer never returns a partial answer.
pub struct Search {
    prev: Vec<f64>,
    next: Vec<f64>,
    rows: Vec<u16>,
    path: Vec<usize>,
}
impl Search {
    pub fn new(n: usize, budget: usize) -> Self {
        assert!((2..=1025).contains(&n) && (1..=n).contains(&budget));
        Self {
            prev: vec![1.; n + 1],
            next: vec![0.; n + 1],
            rows: vec![0; (n + 1) * budget],
            path: Vec::with_capacity(budget + 2),
        }
    }
    pub fn solve(&mut self, b: &mut Blocks, fast: bool) -> Option<(f64, &[usize])> {
        let n = b.n;
        assert_eq!(self.prev.len(), n + 1);
        self.prev.fill(1.);
        let mut r = 0.;
        let mut accepted = 0;
        for h in 2..=n {
            let start = accepted * (n + 1);
            let cuts = self.rows.get_mut(start..start + n + 1)?;
            let mut layer = Layer {
                b,
                prev: &self.prev,
                next: &mut self.next,
                cuts,
            };
            if fast {
                layer.divide(h, n, h - 1, n - 1)
            } else {
                for j in h..=n {
                    layer.best(j, h - 1, j - 1);
                }
            }
            let value = (self.next[n] - 1.) / h as f64;
            if value <= r {
                break;
            }
            accepted += 1;
            r = value;
            std::mem::swap(&mut self.prev, &mut self.next);
        }
        self.path.clear();
        let mut end = n;
        self.path.push(end);
        for row in (0..accepted).rev() {
            end = self.rows[row * (n + 1) + end] as usize;
            self.path.push(end);
        }
        self.path.push(0);
        self.path.reverse();
        Some((r, &self.path))
    }
}

pub fn radius(b: &mut Blocks, fast: bool) -> (f64, Vec<usize>) {
    // 24 rows cover the recorded cases. This is a sizing hint, not a bound.
    let mut budget = b.n.min(24);
    loop {
        let mut scratch = Search::new(b.n, budget);
        if let Some((r, _)) = scratch.solve(b, fast) {
            return (r, scratch.path);
        }
        budget = b.n.min(budget * 2);
    }
}

// Prefix prices A(j) use half-open blocks. A later cut gains relative
// to an earlier cut as the right endpoint advances.
pub fn prefixes(b: &mut Blocks, r: f64) -> Vec<f64> {
    let mut a = vec![0.; b.n + 1];
    let mut stack: Vec<(usize, usize)> = Vec::with_capacity(b.n);
    for i in 0..b.n {
        let mut start = i + 1;
        while let Some(&(old, s)) = stack.last() {
            let mut lo = s.max(i + 1);
            let mut hi = b.n + 1;
            while lo < hi {
                let mid = (lo + hi) / 2;
                if a[i] + b.weight(i, mid) >= a[old] + b.weight(old, mid) {
                    hi = mid
                } else {
                    lo = mid + 1
                }
            }
            if lo <= s {
                stack.pop();
            } else {
                start = lo;
                break;
            }
        }
        if start <= b.n {
            stack.push((i, start))
        }
        let current = stack.partition_point(|&(_, s)| s <= i + 1);
        let winner = stack[current - 1].0;
        a[i + 1] = a[winner] + b.weight(winner, i + 1) - r;
    }
    a
}

// Switch times of the decreasing block masses in the entry rule.
pub fn center(b: &Blocks, a: &[f64]) -> Vec<f64> {
    let mut hull = vec![(0usize, 0f64)];
    for j in 1..=b.n {
        let eligible = (j - 1) as f64 / (b.n - 1) as f64;
        let mut start = eligible;
        while let Some(&(i, at)) = hull.last() {
            let diff = a[j] - a[i];
            let mut lo = eligible.max(at);
            if diff < 0. {
                start = 3.;
                break;
            }
            if b.mass(i, j, lo) <= diff {
                if lo <= at {
                    hull.pop();
                    continue;
                }
                start = lo;
                break;
            }
            let mut hi = 2.;
            for _ in 0..54 {
                let t = (lo + hi) * 0.5;
                if b.mass(i, j, t) <= diff {
                    hi = t
                } else {
                    lo = t
                }
            }
            start = hi;
            break;
        }
        if start <= 2. {
            hull.push((j, start))
        }
    }
    let mut law = vec![0.; b.n];
    let mut k = 0;
    for (j, t) in hull {
        while k < j {
            law[k] = b.point(k, t);
            k += 1
        }
    }
    let sum: f64 = law.iter().sum();
    assert!((sum - 1.).abs() < 1e-7);
    for v in &mut law {
        *v /= sum
    }
    // Complementing every Bernoulli label preserves the family on [0,1].
    // Average the two laws so ties have no left/right preference.
    for i in 0..b.n / 2 {
        let j = b.n - 1 - i;
        let midpoint = 0.5 * (law[i] + law[j]);
        law[i] = midpoint;
        law[j] = midpoint;
    }
    law
}
