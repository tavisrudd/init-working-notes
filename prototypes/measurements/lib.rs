//! Binary split experiments. Fixed Beta(1,1) priors and stationary independent rewards.
//! Counts never include pseudo-observations. Margins are absolute probabilities.
#[allow(dead_code)]
#[path = "random.rs"]
mod random;
#[path = "rope.rs"]
mod rope;
use random::Random;
include!("small.rs");
include!("info.rs");
include!("sampler.rs");

pub mod curtail;
pub const MAX_TRIALS: u32 = 1_000_000;

#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub enum Error {
    InvalidCounts,
    InvalidMargin,
    InvalidThreshold,
    Nonmonotone,
    Capacity,
}

#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub enum Arm {
    A,
    B,
}

#[derive(Debug, Copy, Clone, PartialEq)]
pub enum Policy {
    Thompson,
    PracticalTies,
    TrafficGate,
}

#[derive(Debug, Copy, Clone, Default, PartialEq, Eq)]
pub struct Counts {
    wins: u32,
    trials: u32,
}
impl Counts {
    pub fn new(wins: u32, trials: u32) -> Result<Self, Error> {
        if wins > trials {
            return Err(Error::InvalidCounts);
        }
        if trials > MAX_TRIALS {
            return Err(Error::Capacity);
        }
        Ok(Self { wins, trials })
    }
    pub fn observed(self) -> (u32, u32) {
        (self.wins, self.trials)
    }
    pub fn mean(self) -> f64 {
        (self.wins + 1) as f64 / (self.trials + 2) as f64
    }
    /// Expected information from the next outcome in nats.
    pub fn information(self) -> f64 {
        let x = self.wins as usize + 1;
        let y = (self.trials - self.wins) as usize + 1;
        (h(x) + h(y) - h(x + y)) / (x + y) as f64
    }
}
fn log_factorial(n: u32) -> f64 {
    if n < 16 {
        return (2..=n).map(|x| (x as f64).ln()).sum();
    }
    let x = n as f64;
    let z = 1. / x;
    let v = z * z;
    (x + 0.5) * x.ln() - x
        + 0.9189385332046727
        + z * (1. / 12. + v * (-1. / 360. + v * (1. / 1260. + v * (-1. / 1680. + v / 1188.))))
}
fn log_evidence(w: u32, n: u32) -> f64 {
    log_factorial(w) + log_factorial(n - w) - log_factorial(n + 1)
}

#[derive(Debug, Copy, Clone, Default)]
pub struct Experiment {
    a: Counts,
    b: Counts,
}
#[derive(Debug, Copy, Clone)]
pub struct Posterior {
    pub worse: f64,
    pub equivalent: f64,
    pub better: f64,
    pub lift: f64,
    pub log_bf: f64,
    pub thompson_b: f64,
    pub gated: bool,
}
impl Posterior {
    /// Probability of assigning B next. No stopping rule is implied.
    pub fn probability_b(self, policy: Policy) -> f64 {
        match policy {
            Policy::Thompson => self.thompson_b,
            Policy::TrafficGate if !self.gated => self.thompson_b,
            _ => self.better + 0.5 * self.equivalent,
        }
    }
    /// Expected conversions gained per next visitor versus ordinary Thompson,
    /// conditional on this history. This omits future information value.
    pub fn immediate_gain(self, policy: Policy) -> f64 {
        self.lift * (self.probability_b(policy) - self.thompson_b)
    }
}
fn margin_ok(d: f64) -> Result<(), Error> {
    if (0.0..=1.0).contains(&d) {
        Ok(())
    } else {
        Err(Error::InvalidMargin)
    }
}
impl Experiment {
    pub fn new(a: Counts, b: Counts) -> Self {
        Self { a, b }
    }
    pub fn counts(self, arm: Arm) -> Counts {
        match arm {
            Arm::A => self.a,
            Arm::B => self.b,
        }
    }
    /// Ingest a reward. Returns the log predictive probability before updating.
    pub fn observe(&mut self, arm: Arm, success: bool) -> Result<f64, Error> {
        let s = match arm {
            Arm::A => &mut self.a,
            Arm::B => &mut self.b,
        };
        if s.trials == MAX_TRIALS {
            return Err(Error::Capacity);
        }
        let p = if success { s.mean() } else { 1. - s.mean() };
        s.trials += 1;
        s.wins += success as u32;
        Ok(p.ln())
    }
    /// Log Bayes factor of two rates versus one shared rate, both with
    /// uniform priors. The shared model is distinct from practical equivalence.
    pub fn log_bf(self) -> f64 {
        let (a, b) = (self.a, self.b);
        log_evidence(a.wins, a.trials) + log_evidence(b.wins, b.trials)
            - log_evidence(a.wins + b.wins, a.trials + b.trials)
    }
    fn gate(self) -> bool {
        let n = self.a.trials + self.b.trials;
        n >= 20 && 20 * self.a.trials.max(self.b.trials) >= 17 * n
    }
    pub fn posterior(self, margin: f64) -> Result<Posterior, Error> {
        margin_ok(margin)?;
        let (a, b) = (self.a, self.b);
        let calc = |d| rope::compare(a.wins, a.trials, b.wins, b.trials, d);
        let [worse, equivalent, better] = calc(margin);
        Ok(Posterior {
            worse,
            equivalent,
            better,
            lift: b.mean() - a.mean(),
            log_bf: self.log_bf(),
            thompson_b: if margin == 0. { better } else { calc(0.)[2] },
            gated: self.gate(),
        })
    }
}
/// Seeded posterior draws for simulation. This fast path skips quadrature.
pub struct Allocator(Sampler);
impl Allocator {
    pub fn new(seed: u64) -> Self {
        Self(Sampler {
            r: Random(seed),
            spare: None,
        })
    }
    pub fn choose(&mut self, state: Experiment, margin: f64, policy: Policy) -> Result<Arm, Error> {
        margin_ok(margin)?;
        let mut sample = |c: Counts| {
            self.0
                .beta((c.wins + 1) as f64, (c.trials - c.wins + 1) as f64)
        };
        let diff = sample(state.b) - sample(state.a);
        let ties =
            policy == Policy::PracticalTies || (policy == Policy::TrafficGate && state.gate());
        let b = if diff == 0. || (ties && diff.abs() <= margin) {
            self.0.r.open() < 0.5
        } else {
            diff > 0.
        };
        Ok(if b { Arm::B } else { Arm::A })
    }
}
#[no_mangle]
pub extern "C" fn extra(sa: u32, na: u32, sb: u32, nb: u32, field: u32) -> f64 {
    let (Ok(a), Ok(b)) = (Counts::new(sa, na), Counts::new(sb, nb)) else {
        return f64::NAN;
    };
    let state = Experiment::new(a, b);
    match field {
        0 => state.log_bf(),
        1 => a.information(),
        2 => b.information(),
        3 => state.gate() as u8 as f64,
        _ => f64::NAN,
    }
}
#[cfg(test)]
mod tests;
