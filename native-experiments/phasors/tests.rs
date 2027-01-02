use super::*;
#[test]
fn multinomial_expansion() {
    let inv = inverses(64);
    for a in 0..=4 {
        for b in 0..=4 {
            for c in 0..=4 {
                let w = Walk { copies: [a, b, c] };
                let mut state = vec![0; w.size()];
                let mut out = [0; 65];
                let mut reference = [0; 65];
                direct(w, &mut reference, &inv);
                symmetric(w, &mut out, &inv, &mut state);
                assert_eq!(out, reference);
            }
        }
    }
}
#[test]
fn two_steps() {
    let inv = inverses(4);
    let mut out = [0; 5];
    two(&mut out, &inv);
    assert_eq!(out, [1, 5, 33, 245, 1921])
}
