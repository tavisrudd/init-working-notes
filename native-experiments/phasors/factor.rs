use super::recurrence::P;
// Coefficients of y^r for one unit length, before the factorial rescaling.
pub fn power(r: usize, out: &mut [u64], inv: &[u64]) {
    assert!((1..=50).contains(&r));
    let mut state = [0u64; 51];
    state[0] = 1;
    out[0] = 1;
    for k in 1..out.len() {
        let mut next = 0;
        for i in (1..=r).rev() {
            let v = (r - i) as u64 * next + i as u64 * state[i - 1];
            next = v % P * inv[k] % P;
            state[i] = next;
        }
        state[0] = r as u64 * next % P * inv[k] % P;
        out[k] = state[0];
    }
}
