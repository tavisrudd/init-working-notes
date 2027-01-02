#[path = "../clock.rs"]
mod clock;
mod recurrence;
use recurrence::*;
use std::hint::black_box;
fn main() {
    clock::header();
    for m in [256, 1024, 4096] {
        let w = WALKS[1];
        let inv = inverses(m);
        let mut out = vec![0; m + 1];
        let mut state = vec![0; w.size()];
        clock::measure(
            &format!("direct-{m}"),
            ["symmetric", "convolution"],
            m + 1,
            |i| {
                if i == 0 {
                    symmetric(w, &mut out, black_box(&inv), &mut state)
                } else {
                    direct(w, &mut out, black_box(&inv))
                }
                checksum(&out)
            },
        );
    }
    for m in [4096, 16384, 100000] {
        let inv = inverses(m);
        let mut out = vec![0; m + 1];
        let mut state = vec![0; 4];
        clock::measure(&format!("pair-{m}"), ["symmetric", "scalar"], m + 1, |i| {
            if i == 0 {
                symmetric(WALKS[0], &mut out, black_box(&inv), &mut state)
            } else {
                two(&mut out, black_box(&inv))
            }
            checksum(&out)
        });
    }
}
