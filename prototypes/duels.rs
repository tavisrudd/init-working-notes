//! Uniform-pair label copying with and without redundant duel queries.
//!
//! Candidates have fixed weights 4, 1, ..., 1. Only labels move.
//! This deterministic simulation uses pseudorandom streams for illustration.

use super::next;

// Rejection removes the modulo bias for an ideal uniform 64-bit source.
fn below(state: &mut u64, bound: u64) -> u64 {
    let threshold = bound.wrapping_neg() % bound;
    loop {
        let x = next(state);
        if x >= threshold {
            return x % bound;
        }
    }
}

/// Return total pair draws, actual duel queries, and label-zero selections.
///
/// Supports 2 through 64 candidates. Zero repetitions return zero counts.
/// Both modes use the same pairs and the same per-draw coin stream. Baseline
/// queries every drawn pair. The other mode skips pairs with identical labels.
/// Counts panic on overflow instead of silently wrapping.
pub fn trial(size: u32, repeats: u32, baseline: bool) -> (u64, u64, u64) {
    assert!((2..=64).contains(&size));
    let mut draws = 0_u64;
    let mut queries = 0_u64;
    let mut selected_zero = 0_u64;
    for run in 0..u64::from(repeats) {
        let mut labels = [0_u8; 64];
        let mut counts = [0_u8; 64];
        for i in 0..size as usize {
            labels[i] = i as u8;
            counts[i] = 1;
        }
        let mut classes = size;
        let mut pair_rng = run ^ 0xa076_1d64_78bd_642f;
        let mut coin_key = run ^ 0xe703_7ed1_a0b4_28db;
        while classes > 1 {
            let a = below(&mut pair_rng, u64::from(size)) as usize;
            let b0 = below(&mut pair_rng, u64::from(size - 1)) as usize;
            let b = b0 + usize::from(b0 >= a);
            draws = draws.checked_add(1).expect("pair count overflow");
            // Advance once per pair in both modes, including skipped pairs.
            let mut coin_rng = next(&mut coin_key);
            if baseline || labels[a] != labels[b] {
                queries = queries.checked_add(1).expect("duel count overflow");
                let wa = if a == 0 { 4 } else { 1 };
                let wb = if b == 0 { 4 } else { 1 };
                let loser = if below(&mut coin_rng, wa + wb) < wa {
                    b
                } else {
                    a
                };
                let winner = if loser == a { b } else { a };
                let old = labels[loser] as usize;
                let new = labels[winner] as usize;
                if old != new {
                    counts[old] -= 1;
                    counts[new] += 1;
                    labels[loser] = new as u8;
                    if counts[old] == 0 {
                        classes -= 1;
                    }
                }
            }
        }
        selected_zero += u64::from(labels[0] == 0);
    }
    (draws, queries, selected_zero)
}
