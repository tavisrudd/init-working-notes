#[path = "../clock.rs"]
mod clock;
mod gaps;
#[allow(dead_code)]
#[path = "../random.rs"]
mod random;
mod weights;
use gaps::*;
use std::hint::black_box;
use weights::Work;
fn main() {
    clock::header();
    for k in [16usize, 32, 64, 128, 256] {
        let h = k.isqrt();
        for ratio in [RATIOS[0], RATIOS[3]] {
            let n = count(k, h, ratio);
            let data: Vec<_> = (0..256)
                .map(|i| {
                    let mut x = vec![0; n];
                    sample(&mut x, seed(k, h, ratio, i));
                    x
                })
                .collect();
            let mut buf = vec![0; n];
            let mut kept = vec![0; n - h];
            let mut work = Work::new(n - h, k);
            let tag = format!("{k}-{h}-{ratio}-{n}");
            clock::measure(&format!("scan-{tag}"), ["sort_and_scan"], 256, |_| {
                let mut rejected = 0;
                for x in black_box(&data) {
                    buf.copy_from_slice(x);
                    buf.sort_unstable();
                    rejected += u64::from(largest(&buf, h).fails(k));
                }
                rejected
            });
            let size = if k <= 64 { 32 } else { 4 };
            clock::measure(&format!("decide-{tag}"), ["screen_and_solve"], size, |_| {
                let mut score = 0;
                for x in black_box(&data[..size]) {
                    buf.copy_from_slice(x);
                    buf.sort_unstable();
                    let arc = largest(&buf, h);
                    if arc.fails(k) {
                        score += 1000;
                        continue;
                    }
                    survivors(&buf, arc, &mut kept);
                    if work.solve(&kept).is_some() {
                        score += 1
                    }
                }
                score
            });
        }
    }
}
