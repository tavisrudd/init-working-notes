//! Emit paired times after one warmup per implementation.
use std::hint::black_box;
use std::time::Instant;

fn main() {
    let args: Vec<u32> = std::env::args()
        .skip(1)
        .map(|s| s.parse().unwrap())
        .collect();
    let [task, x, y, z, count, rounds]: [u32; 6] = args.try_into().unwrap();
    assert!(count > 0 && rounds > 0);
    let solve = |side| {
        experiment::run(
            black_box(task),
            black_box(x),
            black_box(y),
            black_box(z),
            black_box(side),
        )
    };
    let answers = [solve(0), solve(1)];
    for out in &answers {
        println!("{out:?}");
    }
    for r in 0..rounds {
        let mut times = [0; 2];
        for side in [r % 2, 1 - r % 2] {
            let start = Instant::now();
            let mut result = [[0u8; 8]; 4];
            for _ in 0..count {
                result = black_box(solve(side).map(u64::to_le_bytes));
            }
            times[side as usize] = start.elapsed().as_nanos();
            assert_eq!(result.map(u64::from_le_bytes), answers[side as usize]);
        }
        println!("{times:?}");
    }
}
