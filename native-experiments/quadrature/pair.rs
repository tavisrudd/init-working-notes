mod gaps;
#[allow(dead_code)]
#[path = "../random.rs"]
mod random;
mod weights;
use gaps::*;
use weights::Work;
fn main() {
    for k in [16usize, 32, 64] {
        let h = k.isqrt();
        for &ratio in &RATIOS[..4] {
            let n = count(k, h, ratio);
            let mut x = vec![0; n];
            let mut kept = vec![0; n - h];
            let mut w = Work::new(n - h, k);
            for i in 0..32 {
                sample(&mut x, seed(k, h, ratio, i));
                x.sort_unstable();
                let arc = largest(&x, h);
                survivors(&x, arc, &mut kept);
                let status = if arc.fails(k) {
                    "hole"
                } else if w.solve(&kept).is_some() {
                    "weights"
                } else {
                    "unresolved"
                };
                print!("{k} {h} {ratio} {i} {status}");
                for v in &kept {
                    print!(" {v}")
                }
                if status == "weights" {
                    for v in &w.weights {
                        print!(" {v}")
                    }
                }
                println!();
            }
        }
    }
}
