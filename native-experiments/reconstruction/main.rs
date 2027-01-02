mod blocks;
mod cert;
mod search;
#[cfg(test)]
mod tests;
use blocks::Blocks;
use cert::*;
use search::*;
fn main() {
    println!("trials,grid,estimate,lower_units,upper_units,checked_rows,visits,evaluated,cuts,settings,law");
    for m in [3, 32, 128, 512, 1024] {
        let h = (32 * m as u64).max(1024);
        let mut b = Blocks::new(m);
        let (r, cuts) = radius(&mut b, true);
        let a = prefixes(&mut b, r);
        let q = law(&center(&b, &a));
        let settings: Vec<_> = cuts
            .windows(2)
            .map(|c| (b.peak(c[0], c[1]) * h as f64).round() as u64)
            .collect();
        let (lo, hi, calls) = check(&q, &cuts, &settings, h, true);
        assert!(hi - lo <= S / 4096);
        print!(
            "{m},{h},{r:.12},{lo},{hi},{calls},{},{},",
            b.requests, b.evaluated
        );
        for x in cuts {
            print!("{x} ")
        }
        print!(",");
        for x in settings {
            print!("{x} ")
        }
        print!(",");
        for (i, x) in q.iter().enumerate() {
            if i != 0 {
                print!(" ")
            }
            print!("{x}")
        }
        println!();
    }
}
