use super::*;
// Start from empty storage, ingest and edit the history once, then issue
// the entire query batch. Both stores reuse capacity between trials.
pub fn run() {
    let trace = Trace::<2>::new(131072, 50000, false);
    let mut m = Summary::new::<2>(1e-6);
    let mut store = vec![Packed::from(trace.start[0]); trace.start.len()];
    let grid = grid::<2>();
    for count in [128, 512, 1024] {
        let queries: Vec<_> = (0..count).map(|i| grid[(i * 37) % grid.len()]).collect();
        clock::measure(
            &format!("workload-{count}"),
            ["moment", "tile"],
            count,
            |i| {
                let t = black_box(&trace);
                let qs = black_box(&queries);
                if i == 0 {
                    m.n = 0;
                    m.rows.fill([0; 2]);
                    for &item in &t.start {
                        m.edit(item, 1)
                    }
                    for &(_, a, b) in &t.changes {
                        m.edit(a, -1);
                        m.edit(b, 1)
                    }
                    qs.iter().map(|&q| m.query(q)).sum::<f64>().to_bits()
                } else {
                    for (slot, &x) in store.iter_mut().zip(&t.start) {
                        *slot = Packed::from(x)
                    }
                    for &(j, _, x) in &t.changes {
                        store[j] = Packed::from(x)
                    }
                    tile(&store, qs).to_bits()
                }
            },
        );
    }
}
