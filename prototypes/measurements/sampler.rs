struct Sampler {
    r: Random,
    spare: Option<f64>,
}
impl Sampler {
    fn normal(&mut self) -> f64 {
        if let Some(z) = self.spare.take() {
            return z;
        }
        loop {
            let u = 2. * self.r.open() - 1.;
            let v = 2. * self.r.open() - 1.;
            let x = u * u + v * v;
            if x < 1. && x > 0. {
                let s = (-2. * x.ln() / x).sqrt();
                self.spare = Some(v * s);
                return u * s;
            }
        }
    }
    #[inline(always)]
    fn gamma(&mut self, shape: f64) -> f64 {
        // Marsaglia and Tsang for shape >= 1. The squeeze is sufficient.
        if shape == 1. {
            return -self.r.open().ln();
        }
        let d = shape - 1. / 3.;
        let c = 1. / (9. * d).sqrt();
        loop {
            let x = self.normal();
            let v = 1. + c * x;
            if v <= 0. {
                continue;
            }
            let v = v * v * v;
            let u = self.r.open();
            if u < 1. - 0.0331 * x * x * x * x || u.ln() < 0.5 * x * x + d * (1. - v + v.ln()) {
                return d * v;
            }
        }
    }
    #[inline(always)]
    fn beta(&mut self, a: f64, b: f64) -> f64 {
        let x = self.gamma(a);
        x / (x + self.gamma(b))
    }
}
