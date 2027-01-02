//! Standalone implementations of the experiments. No network or I/O.
mod calibration;
mod channels;
mod duels;
mod matching;
pub mod overlap;

#[cfg(test)]
mod tests;

// SplitMix64. Test inputs are reproducible streams, not sources of entropy.
fn next(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

// Input bounds keep the demonstrators small enough for a browser worker.
// Mode 0 uses the featured method. Mode 1 uses a matched comparison.
// Mode 2 uses the earlier statistical guarantee for the first two tasks.
pub fn run(task: u32, x: u32, y: u32, z: u32, mode: u32) -> [u64; 4] {
    assert!(mode <= 2);
    match task {
        0 => calibration::scores(x, y, z, mode),
        1 => calibration::cv(x, y, z, mode),
        2 if x < 4 && y <= 1_000_000 && mode < 2 => [matching::trial(x, y, mode == 1), 0, 0, 0],
        3 if y <= 16_384 && mode < 2 => {
            let (draws, queries, selected) = duels::trial(x, y, mode == 1);
            [draws, queries, selected, 0]
        }
        4 if mode < 2 => overlap::trial(x, y, z, mode == 1, 0),
        5 => channels::batch(x, y, z, mode),
        _ => panic!("outside demonstration range"),
    }
}

#[cfg(target_arch = "wasm32")]
mod web {
    use std::sync::atomic::{AtomicU64, Ordering};
    static ANSWER: [AtomicU64; 4] = [const { AtomicU64::new(0) }; 4];

    // One instance per worker. Every call finishes before the next one starts.
    #[no_mangle]
    pub extern "C" fn compute(task: u32, x: u32, y: u32, z: u32, mode: u32) {
        for (slot, value) in ANSWER.iter().zip(super::run(task, x, y, z, mode)) {
            slot.store(value, Ordering::Relaxed);
        }
    }

    #[no_mangle]
    pub extern "C" fn field(i: usize) -> u64 {
        ANSWER[i].load(Ordering::Relaxed)
    }
}
