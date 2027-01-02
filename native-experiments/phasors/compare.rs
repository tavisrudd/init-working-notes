#[path = "../clock.rs"]
mod clock;
mod factor;
mod recurrence;
use recurrence::*;
use std::hint::black_box;
unsafe extern "C" {
    fn reuse(out: *mut u64, inv: *const u64, n: i64, copies: i64, groups: i64, supplied: i32);
    fn series(out: *mut u64, inv: *const u64, n: i64, copies: *const u64, logs: i32);
}
fn solve(w: Walk, last: usize, i: usize) -> Vec<u64> {
    let inv = inverses(last);
    let mut out = vec![0; last + 1];
    match i {
        0 => symmetric(w, &mut out, &inv, &mut vec![0; w.size()]),
        1 | 2 => {
            let copies = w.copies.map(|x| x as u64);
            // Both arrays have last+1 elements, copies has three, and C
            // writes only to the fresh output for the duration of this call.
            unsafe {
                series(
                    out.as_mut_ptr(),
                    inv.as_ptr(),
                    out.len() as i64,
                    copies.as_ptr(),
                    (i == 2) as i32,
                )
            }
        }
        3 | 4 => {
            let count = w.copies[0];
            let groups = if w.copies[2] == 0 { 2 } else { 3 };
            assert!(w.copies[..groups].iter().all(|&x| x == count));
            if i == 3 {
                factor::power(count, &mut out, &inv);
            }
            // C consumes the input coefficients in place if supplied.
            // out and inv are disjoint and hold out.len() elements each.
            unsafe {
                reuse(
                    out.as_mut_ptr(),
                    inv.as_ptr(),
                    out.len() as i64,
                    count as i64,
                    groups as i64,
                    (i == 3) as i32,
                )
            }
        }
        _ => unreachable!(),
    }
    out
}
fn main() {
    clock::header();
    for (case, w) in WALKS.iter().copied().enumerate() {
        for last in [4096, 16384, 100000] {
            let warm = solve(w, last, 0);
            assert_eq!(warm, solve(w, last, 1));
            assert_eq!(warm, solve(w, last, 2));
            assert_eq!(warm, solve(w, last, 3));
            assert_eq!(warm, solve(w, last, 4));
            if case == 0 {
                let mut tiny = vec![0; last + 1];
                two(&mut tiny, &inverses(last));
                assert_eq!(tiny, warm)
            }
            let mut prefix = vec![0; 33];
            direct(w, &mut prefix, &inverses(32));
            assert_eq!(prefix, warm[..33]);
            clock::measure(
                &format!("walk-{case}-{last}"),
                [
                    "symmetric",
                    "flint_pow",
                    "flint_log",
                    "hybrid",
                    "flint_reuse",
                ],
                last + 1,
                |i| {
                    let out = solve(black_box(w), last, i);
                    checksum(black_box(&out))
                },
            );
        }
    }
}
