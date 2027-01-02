use super::random::Random;
pub const N: usize = 64;
pub const PAIRS: usize = N * (N - 1) / 2;
pub struct Oracle {
    pub rng: Random,
    strength: u64,
    pub calls: u64,
    pub pairs: u64,
}
impl Oracle {
    pub fn new(seed: u64, strength: u64) -> Self {
        Self {
            rng: Random(seed),
            strength,
            calls: 0,
            pairs: 0,
        }
    }
    #[inline]
    pub fn pair(&mut self) -> (usize, usize) {
        self.pairs += 1;
        let i = self.rng.below(N as u64) as usize;
        let j = self.rng.below(N as u64 - 1) as usize;
        (i, j + usize::from(j >= i))
    }
    #[inline]
    pub fn win(&mut self, i: usize, j: usize) -> (usize, usize) {
        self.calls += 1;
        let first = if i == 0 || j == 0 {
            (self.rng.below(self.strength + 1) != 0) == (i == 0)
        } else {
            self.rng.next() >> 63 == 1
        };
        if first {
            (i, j)
        } else {
            (j, i)
        }
    }
}
pub struct Labels {
    pub label: [usize; N],
    count: [u8; N],
}
impl Labels {
    pub fn new() -> Self {
        Self {
            label: std::array::from_fn(|i| i),
            count: [1; N],
        }
    }
    #[inline]
    pub fn step<const SKIP: bool>(&mut self, q: &mut Oracle) -> Option<usize> {
        let (i, j) = q.pair();
        if SKIP && self.label[i] == self.label[j] {
            return None;
        }
        let (w, l) = q.win(i, j);
        let (a, b) = (self.label[w], self.label[l]);
        if a == b {
            return None;
        }
        self.label[l] = a;
        self.count[b] -= 1;
        self.count[a] += 1;
        (self.count[a] == N as u8).then_some(a)
    }
}
pub fn consensus<const SKIP: bool>(q: &mut Oracle) -> usize {
    let mut state = Labels::new();
    loop {
        if let Some(x) = state.step::<SKIP>(q) {
            return x;
        }
    }
}

// Fit a regularized Bradley-Terry model from a fresh uniform-pair budget.
// Two pseudo-games per player against a fixed unit anchor, one win each.
pub fn fitted(q: &mut Oracle) -> usize {
    let mut wins = [1u16; N];
    let mut games = [[0u16; N]; N];
    for _ in 0..PAIRS {
        let (i, j) = q.pair();
        let (w, _) = q.win(i, j);
        wins[w] += 1;
        games[i][j] += 1;
        games[j][i] += 1;
    }
    let mut x = [1.; N];
    for _ in 0..32 {
        let mut denom = x.map(|v| 2. / (1. + v));
        for i in 0..N {
            for j in 0..i {
                let inc = games[i][j] as f64 / (x[i] + x[j]);
                denom[i] += inc;
                denom[j] += inc;
            }
        }
        for i in 0..N {
            x[i] = wins[i] as f64 / denom[i]
        }
    }
    let mut target = q.rng.open() * x.iter().sum::<f64>();
    for (i, z) in x.into_iter().enumerate() {
        target -= z;
        if target <= 0. {
            return i;
        }
    }
    N - 1
}
