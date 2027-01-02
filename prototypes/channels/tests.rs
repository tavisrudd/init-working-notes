use super::*;

#[test]
fn all_designs() {
    for d in 1..=100 {
        for h in 1..=16 {
            for protect in [false, true] {
                let plan = direct(d, h, protect);
                assert_eq!(plan, corners(d, h, protect), "{d} {h} {protect}");
            }
        }
    }
    assert_eq!(direct(10, 4, false), [2, 0, 0, 161]);
    assert_eq!(direct(10, 4, true), [5, 161, 0, 161]);
    assert_eq!(direct(1, 1, true), NO_PLAN);
    assert_eq!(direct(1, 4, true), [0; 4]);
    assert_eq!(direct(10, 1, true)[0], 7);
}
