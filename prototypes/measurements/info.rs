// H(x) = x (psi(x+1) - log(x)). The first omitted term at x=32
// has magnitude (691/32760)/32^11 < 6e-19.
#[inline(always)]
fn h(x: usize) -> f64 {
    if x < 32 {
        SMALL[x]
    } else {
        let z = 1.0 / x as f64;
        let q = z * z;
        0.5 - z
            * (1. / 12. + q * (-1. / 120. + q * (1. / 252. + q * (-1. / 240. + q * (1. / 132.)))))
    }
}
