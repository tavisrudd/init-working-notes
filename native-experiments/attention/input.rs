use super::random::Random;
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Item<const D: usize> {
    pub key: [f64; D],
    pub value: f64,
}
pub fn dot<const D: usize>(x: [f64; D], y: [f64; D]) -> f64 {
    let mut sum = 0.;
    for i in 0..D {
        sum += x[i] * y[i];
    }
    sum
}
fn draw<const D: usize>(rng: &mut Random, skew: bool) -> Item<D> {
    loop {
        let mut key = std::array::from_fn(|_| 2. * rng.open() - 1.);
        if dot(key, key) > 1. {
            continue;
        }
        if skew {
            key.fill(0.);
            key[0] = if rng.below(16) == 0 { -1. } else { 1. }
        }
        let value = if skew {
            key[0]
        } else {
            (key[0] + 2. * rng.open() - 1.) * 0.5
        };
        return Item { key, value };
    }
}
// The externally supplied delete payload and slot index belong to the workload.
pub struct Trace<const D: usize> {
    pub start: Vec<Item<D>>,
    pub changes: Vec<(usize, Item<D>, Item<D>)>,
    pub end: Vec<Item<D>>,
}
impl<const D: usize> Trace<D> {
    pub fn new(count: usize, changes: usize, skew: bool) -> Self {
        let mut rng = Random(933938 + count as u64);
        let start: Vec<_> = (0..count).map(|_| draw(&mut rng, skew)).collect();
        let mut end = start.clone();
        let changes = (0..changes)
            .map(|_| {
                let i = rng.below(count as u64) as usize;
                let before = end[i];
                let after = draw(&mut rng, skew);
                end[i] = after;
                (i, before, after)
            })
            .collect();
        Self {
            start,
            changes,
            end,
        }
    }
}
pub fn grid<const D: usize>() -> Vec<[f64; D]> {
    let mut queries = vec![];
    for i in -16..=16 {
        let width = if D == 1 { 0 } else { 16 };
        for j in -width..=width {
            if i * i + j * j <= 256 {
                let mut q = [0.; D];
                q[0] = i as f64 / 16.;
                if D == 2 {
                    q[1] = j as f64 / 16.
                }
                queries.push(q)
            }
        }
    }
    queries
}
pub fn exact<const D: usize>(active: &[Item<D>], q: [f64; D]) -> f64 {
    let (mut num, mut z) = (0., 0.);
    for item in active {
        let w = dot(item.key, q).exp();
        num += w * item.value;
        z += w;
    }
    num / z
}
