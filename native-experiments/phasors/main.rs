mod recurrence;
use recurrence::*;
#[cfg(test)]
mod tests;
fn main() {
    println!("walk,order,states,last,checksum");
    for (case, w) in WALKS.iter().copied().enumerate() {
        let inv = inverses(100000);
        let mut out = vec![0; 100001];
        let mut state = vec![0; w.size()];
        symmetric(w, &mut out, &inv, &mut state);
        let mut check = vec![0; 257];
        direct(w, &mut check, &inv);
        assert_eq!(check, out[..257]);
        if case == 0 {
            check.resize(out.len(), 0);
            two(&mut check, &inv);
            assert_eq!(check, out)
        }
        for k in [256, 4096, 16384, 100000] {
            println!(
                "{case},{k},{},{},{}",
                w.size(),
                out[k],
                checksum(&out[..=k])
            )
        }
    }
}
