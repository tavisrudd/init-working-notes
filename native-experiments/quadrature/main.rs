mod gaps;
#[allow(dead_code)]
#[path = "../random.rs"]
mod random;
mod weights;
use gaps::*;
use weights::Work;
#[cfg(test)]
mod tests;
fn main() {
    println!("degree,loss,scale_percent,n,trials,holes,attempted,solved,iterations");
    for k in [16usize, 32, 64, 128, 256] {
        for h in [0, (k as f64).ln().floor() as usize, k.isqrt()] {
            for ratio in RATIOS {
                let n = count(k, h, ratio);
                let mut data = vec![0; n];
                let mut kept = vec![0; n - h];
                let mut work = Work::new(n - h, k);
                let mut holes = 0;
                let mut attempted = 0;
                let mut solved = 0;
                let mut it = 0;
                for i in 0..1024 {
                    sample(&mut data, seed(k, h, ratio, i));
                    data.sort_unstable();
                    let arc = largest(&data, h);
                    if arc.fails(k) {
                        holes += 1;
                        continue;
                    }
                    if i < if k <= 64 { 32 } else { 4 } {
                        attempted += 1;
                        survivors(&data, arc, &mut kept);
                        if let Some(cost) = work.solve(&kept) {
                            solved += 1;
                            it += cost;
                        }
                    }
                }
                println!("{k},{h},{ratio},{n},1024,{holes},{attempted},{solved},{it}");
            }
        }
    }
}
