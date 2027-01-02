use super::model::*;
pub enum Transition {
    Dense(Vec<f64>),
    Sparse(Vec<usize>, Vec<(usize, f64)>),
}
pub struct Filter {
    pub p: Transition,
    pub emit: Vec<f64>,
    pub a: Vec<f64>,
    pub b: Vec<f64>,
}
impl Filter {
    pub fn prepare(model: &Model, sparse: bool) -> Self {
        let convert = |x: u32| x as f64 / TOTAL as f64;
        let p = if sparse {
            let mut edges = Vec::new();
            let mut offsets = Vec::with_capacity(model.n + 1);
            offsets.push(0);
            for row in model.weights.chunks_exact(model.n) {
                for (j, &v) in row.iter().enumerate() {
                    if v != 0 {
                        edges.push((j, convert(v)))
                    }
                }
                offsets.push(edges.len());
            }
            Transition::Sparse(offsets, edges)
        } else {
            Transition::Dense(model.weights.iter().copied().map(convert).collect())
        };
        Self {
            p,
            emit: model.emission.iter().map(|&x| x as f64 / 256.).collect(),
            a: vec![0.; model.n],
            b: vec![0.; model.n],
        }
    }
    pub fn step(&mut self, observation: bool) -> f64 {
        let n = self.a.len();
        self.b.fill(0.);
        match &self.p {
            Transition::Dense(data) => {
                for (&mass, row) in self.a.iter().zip(data.chunks_exact(n)) {
                    for (y, &v) in self.b.iter_mut().zip(row) {
                        *y = mass.mul_add(v, *y)
                    }
                }
            }
            Transition::Sparse(offsets, edges) => {
                for (i, &mass) in self.a.iter().enumerate() {
                    for &(j, v) in &edges[offsets[i]..offsets[i + 1]] {
                        self.b[j] = mass.mul_add(v, self.b[j])
                    }
                }
            }
        }
        let mut total = 0.;
        for (y, &e) in self.b.iter_mut().zip(&self.emit) {
            *y *= if observation { e } else { 1. - e };
            total += *y;
        }
        assert!(total > 0.);
        let inverse = total.recip();
        for x in &mut self.b {
            *x *= inverse
        }
        std::mem::swap(&mut self.a, &mut self.b);
        total
    }
    pub fn run(&mut self, start: &[f64], inputs: &[bool]) -> f64 {
        self.a.copy_from_slice(start);
        let mut ll = 0.;
        for &obs in inputs {
            ll += self.step(obs).ln();
        }
        ll
    }
}
