use super::model::*;
const CAP: usize = 1024;
const GROUND: usize = N;
const RATE: u64 = 12 * (N as u64 - 1);
pub struct Rows {
    data: [[u8; CAP]; N],
    read: [usize; N],
    size: [usize; N],
    missing: u64,
    pub max_depth: usize,
}
impl Rows {
    pub fn new() -> Self {
        Self {
            data: [[0; CAP]; N],
            read: [0; N],
            size: [0; N],
            missing: u64::MAX,
            max_depth: 0,
        }
    }
    fn push(&mut self, row: usize, dest: usize) {
        assert!(
            self.size[row] < CAP,
            "FIFO capacity exceeded. Discard this entire run."
        );
        self.data[row][(self.read[row] + self.size[row]) % CAP] = dest as u8;
        self.size[row] += 1;
        self.max_depth = self.max_depth.max(self.size[row]);
        self.missing &= !(1 << row);
    }
    fn pop(&mut self, mut mask: u64) {
        while mask != 0 {
            let i = mask.trailing_zeros() as usize;
            self.read[i] = (self.read[i] + 1) % CAP;
            self.size[i] -= 1;
            if self.size[i] == 0 {
                self.missing |= 1 << i
            }
            mask &= mask - 1;
        }
    }
    fn head(&self, i: usize) -> usize {
        self.data[i][self.read[i]] as usize
    }
    // Find all cycles, then choose the cycle containing the smallest vertex.
    fn cycle(&self) -> u64 {
        let mut unseen = u64::MAX;
        let mut chosen = 0u64;
        while unseen != 0 {
            let mut path = 0u64;
            let mut i = unseen.trailing_zeros() as usize;
            while i != GROUND && unseen & (1 << i) != 0 {
                unseen &= !(1 << i);
                path |= 1u64 << i;
                i = self.head(i);
            }
            if i != GROUND && path & (1 << i) != 0 {
                let mut cycle = 1u64 << i;
                let mut j = self.head(i);
                while j != i {
                    cycle |= 1u64 << j;
                    j = self.head(j)
                }
                if cycle.trailing_zeros() < chosen.trailing_zeros() {
                    chosen = cycle
                }
            }
        }
        chosen
    }
    fn ready(&mut self) -> Option<usize> {
        while self.missing == 0 {
            let cycle = self.cycle();
            if cycle != 0 {
                self.pop(cycle);
                continue;
            }
            let mut roots = 0u64;
            for i in 0..N {
                if self.head(i) == GROUND {
                    roots |= 1 << i
                }
            }
            self.pop(u64::MAX);
            if roots.is_power_of_two() {
                return Some(roots.trailing_zeros() as usize);
            }
        }
        None
    }
}
pub fn race(q: &mut Oracle) -> (usize, usize, bool) {
    let mut labels = Labels::new();
    let mut rows = Rows::new();
    loop {
        let event = q.rng.below(2 * RATE + 1);
        if event < RATE {
            if let Some(label) = labels.step::<false>(q) {
                return (label, rows.max_depth, false);
            }
            continue;
        }
        if event == 2 * RATE {
            rows.push(q.rng.below(N as u64) as usize, GROUND);
        } else {
            // The first endpoint of a uniform ordered pair is a fair orientation.
            let (i, j) = q.pair();
            let (w, _) = q.win(i, j);
            rows.push(i, w);
        }
        if let Some(root) = rows.ready() {
            return (labels.label[root], rows.max_depth, true);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn choose_cycle_by_member_and_keep_queue() {
        let mut rows = Rows::new();
        for i in 0..N {
            rows.push(
                i,
                match i {
                    0 => 9,
                    9 => 9,
                    3 => 6,
                    6 => 3,
                    _ => GROUND,
                },
            )
        }
        assert_eq!(rows.cycle(), (1 << 3) | (1 << 6));
        assert_eq!(rows.ready(), None);
        assert_eq!(rows.size[9], 1);
        rows.push(3, GROUND);
        rows.push(6, GROUND);
        assert_eq!(rows.ready(), None);
        assert_eq!(rows.size[9], 0);
        for i in 0..N {
            rows.push(i, if i == 4 { GROUND } else { 4 })
        }
        rows.push(9, 4);
        assert_eq!(rows.ready(), Some(4));
    }
    #[test]
    fn queue_wraps() {
        let mut rows = Rows::new();
        for k in 0..3 * CAP {
            rows.push(4, k % N);
            assert_eq!(rows.head(4), k % N);
            rows.pop(1 << 4);
        }
    }
}
