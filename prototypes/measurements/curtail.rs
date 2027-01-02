// Threshold map for one prespecified B-launch decision. Equal fixed arm sizes.
use crate::{Error, Experiment, MAX_TRIALS};
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Status {
    Continue,
    LaunchB,
    NoLaunch,
}
pub struct Boundary {
    n: u32,
    first: Vec<u32>,
}
impl Boundary {
    /// Pay once for the monotone final decision table. The first winning B count
    /// can only increase as A's count increases. n+1 means no count can win.
    pub fn build(n: u32, margin: f64, threshold: f64) -> Result<Self, Error> {
        if n == 0 || n > MAX_TRIALS {
            return Err(Error::Capacity);
        }
        crate::margin_ok(margin)?;
        if !(threshold > 0. && threshold < 1.) {
            return Err(Error::InvalidThreshold);
        }
        let mut first = Vec::with_capacity(n as usize + 1);
        let mut j = 0;
        for i in 0..=n {
            let wins = |k| crate::rope::compare(i, n, k, n, margin)[2] >= threshold;
            while j <= n && !wins(j) {
                j += 1
            }
            if j > 0 && wins(j - 1) {
                return Err(Error::Nonmonotone);
            }
            first.push(j);
        }
        Ok(Self { n, first })
    }
    pub fn cutoffs(&self) -> &[u32] {
        &self.first
    }
    pub fn decision(&self, state: Experiment) -> Result<Status, Error> {
        let (a, na) = state.counts(crate::Arm::A).observed();
        let (b, nb) = state.counts(crate::Arm::B).observed();
        if na > self.n || nb > self.n {
            return Err(Error::Capacity);
        }
        Ok(if b >= self.first[(a + self.n - na) as usize] {
            Status::LaunchB
        } else if b + self.n - nb < self.first[a as usize] {
            Status::NoLaunch
        } else {
            Status::Continue
        })
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn all_completions() {
        let n = 16;
        let cut = Boundary::build(n, 0.01, 0.95).unwrap();
        let mut win = [[false; 17]; 17];
        for i in 0..=n {
            for j in 0..=n {
                win[i as usize][j as usize] = crate::rope::compare(i, n, j, n, 0.01)[2] >= 0.95;
            }
        }
        for na in 0..=n {
            for nb in 0..=n {
                for a in 0..=na {
                    for b in 0..=nb {
                        let mut yes = false;
                        let mut no = false;
                        for i in a..=a + n - na {
                            for j in b..=b + n - nb {
                                let v = win[i as usize][j as usize];
                                yes |= v;
                                no |= !v;
                            }
                        }
                        let s = Experiment::new(
                            crate::Counts::new(a, na).unwrap(),
                            crate::Counts::new(b, nb).unwrap(),
                        );
                        assert_eq!(
                            cut.decision(s).unwrap(),
                            if !yes {
                                Status::NoLaunch
                            } else if !no {
                                Status::LaunchB
                            } else {
                                Status::Continue
                            }
                        );
                    }
                }
            }
        }
    }
}
