// SplitMix64, with rejection for bounded draws. These are repeatable test inputs.
pub struct Random(pub u64);
impl Random {
    #[inline]
    pub fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }
    #[inline]
    pub fn open(&mut self) -> f64 {
        ((self.next() >> 12) as f64 + 0.5) * (1. / 4503599627370496.)
    }
    #[inline]
    pub fn below(&mut self, n: u64) -> u64 {
        let mut x = self.next() as u128 * n as u128;
        if (x as u64) < n {
            let reject = n.wrapping_neg() % n;
            while (x as u64) < reject {
                x = self.next() as u128 * n as u128;
            }
        }
        (x >> 64) as u64
    }
}
