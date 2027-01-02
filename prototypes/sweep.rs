//! Replicate the fixed-load overlap illustration. One line per cell.
use experiment::overlap;
fn main() {
    let repeats: u32 = std::env::args().nth(1).unwrap().parse().unwrap();
    assert!(repeats > 0 && repeats <= 65536);
    for m in [1024, 4096, 16384, 65536, 131072] {
        for denom in [16, 8] {
            let (mut errors, mut sum, mut sum_sq) = (0u64, 0u64, 0u64);
            for i in 0..repeats {
                let [empty, _, _, high] = overlap::trial(m, denom, 12, false, i);
                sum += empty;
                sum_sq += empty * empty;
                errors += u64::from((high == 1) != (denom == 8));
            }
            println!("[{m},{denom},{repeats},{errors},{sum},{sum_sq}]");
        }
    }
}
