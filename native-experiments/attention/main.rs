mod controls;
mod input;
mod moments;
#[path = "../random.rs"]
mod random;
use controls::*;
use input::*;
use moments::*;
#[cfg(test)]
mod tests;
fn check<const D: usize>(size: usize, skew: bool) {
    let trace = Trace::<D>::new(size, 50000, skew);
    let grid = grid::<D>();
    let target: Vec<_> = grid.iter().map(|&q| exact(&trace.end, q)).collect();
    let packed_items: Vec<_> = trace.end.iter().copied().map(Packed::from).collect();
    let tile_error = grid
        .iter()
        .zip(&target)
        .map(|(&q, &v)| (tile(&packed_items, &[q; 16]) / 16. - v).abs())
        .fold(0f64, f64::max);
    let error = grid
        .iter()
        .zip(&target)
        .map(|(&q, &v)| (packed(&packed_items, q) - v).abs())
        .fold(0f64, f64::max);
    for eps in [1e-2, 1e-4, 1e-6] {
        let mut m = Summary::new::<D>(eps);
        let mut f = Fourier::<D>::new(m.bytes());
        for &x in &trace.start {
            m.edit(x, 1);
            f.edit(x, 1.);
        }
        for &(_, old, new) in &trace.changes {
            m.edit(old, -1);
            m.edit(new, 1);
            f.edit(old, -1.);
            f.edit(new, 1.);
        }
        let mut rebuilt = Summary::new::<D>(eps);
        for &x in &trace.end {
            rebuilt.edit(x, 1)
        }
        assert_eq!(m.n, rebuilt.n);
        assert_eq!(m.rows, rebuilt.rows);
        let (mut peak, mut alt, mut fails) = (0f64, 0f64, 0);
        for (&q, &v) in grid.iter().zip(&target) {
            peak = peak.max((m.query(q) - v).abs());
            if let Some(y) = f.query(q) {
                alt = alt.max((y - v).abs())
            } else {
                fails += 1
            }
        }
        assert!(peak <= m.bound);
        println!("{D},{size},{skew},{eps},{},{},{},{},{},{},{peak:.12e},{:.12e},{error:.12e},{alt:.12e},{fails},{tile_error:.12e}",grid.len(),m.degree,m.bytes(),size*size_of::<Packed<D>>(),32*f.rows.len(),8*D*f.rows.len(),m.bound);
        for &x in &trace.end {
            m.edit(x, -1)
        }
        assert_eq!(m.n, 0);
        assert!(m.rows.iter().all(|a| *a == [0; 2]));
    }
}
fn main() {
    println!("dim,records,skew,eps,queries,degree,state_bytes,packed_bytes,fourier_bytes,fourier_param_bytes,worst,analytic,packed_worst,fourier_worst,fourier_invalid,tile_worst");
    for size in [1024, 16384, 131072] {
        for skew in [false, true] {
            check::<1>(size, skew);
            check::<2>(size, skew)
        }
    }
}
