// Run on one pinned CPU. Setup belongs outside unless it is part of the API being measured.
use std::hint::black_box;
use std::time::Instant;
pub fn measure<const K: usize>(
    case: &str,
    methods: [&str; K],
    units: usize,
    mut run: impl FnMut(usize) -> u64,
) {
    let expected: [u64; K] = std::array::from_fn(|i| black_box(run(i)));
    for round in 0..(K * 4).max(8) {
        for offset in 0..K {
            let index = (offset + round) % K;
            let now = Instant::now();
            let result = black_box(run(index));
            let ns = now.elapsed().as_nanos();
            assert_eq!(result, expected[index]);
            println!("{case},{},{units},{round},{ns},{result}", methods[index]);
        }
    }
}
pub fn header() {
    println!("case,method,units,round,ns,result")
}
