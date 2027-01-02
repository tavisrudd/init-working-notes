use super::random::Random;
#[derive(Clone, Copy, Debug)]
pub struct Link {
    pub a: usize,
    pub b: usize,
    pub cost: u32,
}
pub struct Market {
    pub n: usize,
    pub links: Vec<Link>,
    pub cuts: Vec<u64>,
    pub need: u32,
}
impl Market {
    pub fn generate(n: usize, m: usize, loss: usize, seed: u64) -> Self {
        assert!((4..=10).contains(&n) && 2 * n <= m && m <= 60 && (1..=2).contains(&loss));
        let mut rng = Random(94113 + seed + ((n as u64) << 30) + ((m as u64) << 10));
        // Two independent rings guarantee at least four crossing links.
        let mut links = Vec::with_capacity(m);
        for j in 0..m {
            let (a, b) = if j < 2 * n {
                (j % n, (j + 1) % n)
            } else {
                let a = rng.below(n as u64) as usize;
                let b = rng.below(n as u64 - 1) as usize;
                (a, b + usize::from(b >= a))
            };
            links.push(Link {
                a,
                b,
                cost: 1 + rng.below(100) as u32,
            })
        }
        links.sort_by_key(|e| e.cost);
        Self::new(n, links, loss)
    }
    pub fn new(n: usize, links: Vec<Link>, loss: usize) -> Self {
        assert!(links.windows(2).all(|x| x[0].cost <= x[1].cost));
        let mut cuts = Vec::with_capacity((1 << (n - 1)) - 1);
        for set in 1usize..1 << (n - 1) {
            let mut mask = 0u64;
            for (i, edge) in links.iter().enumerate() {
                if ((set >> edge.a) ^ (set >> edge.b)) & 1 == 1 {
                    mask |= 1 << i
                }
            }
            cuts.push(mask)
        }
        cuts.sort_by_key(|c| c.count_ones());
        Self {
            n,
            links,
            cuts,
            need: loss as u32 + 1,
        }
    }
    pub fn all(&self) -> u64 {
        (1u64 << self.links.len()) - 1
    }
    pub fn cost(&self, mut mask: u64) -> u32 {
        let mut sum = 0;
        while mask != 0 {
            sum += self.links[mask.trailing_zeros() as usize].cost;
            mask &= mask - 1;
        }
        sum
    }
    pub fn survives(&self, mask: u64) -> bool {
        self.cuts
            .iter()
            .all(|&c| (mask & c).count_ones() >= self.need)
    }
    pub fn connected(&self, mask: u64) -> bool {
        let mut seen = 1u64;
        loop {
            let old = seen;
            for (i, link) in self.links.iter().enumerate() {
                if mask >> i & 1 == 0 {
                    continue;
                }
                let endpoints = (1u64 << link.a) | (1u64 << link.b);
                if seen & endpoints != 0 {
                    seen |= endpoints
                }
            }
            if old == seen {
                return seen.count_ones() == self.n as u32;
            }
        }
    }
    pub fn check_losses(&self, mask: u64) -> bool {
        if !self.connected(mask) {
            return false;
        }
        let mut a = mask;
        while a != 0 {
            let x = 1 << a.trailing_zeros();
            a -= x;
            if !self.connected(mask ^ x) {
                return false;
            }
            if self.need == 3 {
                let mut b = a;
                while b != 0 {
                    let y = 1 << b.trailing_zeros();
                    b -= y;
                    if !self.connected(mask ^ x ^ y) {
                        return false;
                    }
                }
            }
        }
        true
    }
    pub fn greedy(&self) -> Option<u64> {
        let mut chosen = self.all();
        if !self.survives(chosen) {
            return None;
        }
        for i in (0..self.links.len()).rev() {
            let smaller = chosen ^ (1 << i);
            if self.survives(smaller) {
                chosen = smaller
            }
        }
        Some(chosen)
    }
}
