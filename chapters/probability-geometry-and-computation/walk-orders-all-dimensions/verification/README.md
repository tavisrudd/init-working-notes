# Verification scripts and outputs

All theorems and propositions in this chapter are proved unconditionally in the text.
The files in this directory reproduce the independent numerical checks and bounded
modular scans cited in Remark `rem:scan-evidence`.

## Files

- `verify_orders.py`: Computes even radial moments modulo `2^61 - 1` for the four step
  lists `(1,1,2,3)`, `(1,2,2,3)`, `(1,1,1)`, `(1,2,3)` across dimensions `d = 1, ..., 8`
  (32 cases), certifies no shorter recurrence up to coefficient degree 14, and verifies
  that the monic leading polynomial matches the forced polynomial `P_*` or `Q_*`.
- `verify_orders.out`: Expected output of `python3 -I verify_orders.py`.
- `check_verify_orders.py`: Checks `verify_orders.out` and re-verifies exact rational
  closed forms for `(1,1,2,3)` in `d = 1` and `d = 3`.
- `scan_cancel.rs`: Exhaustive modular scan modulo `2^61 - 1` at a fixed evaluation
  point over all reachable positive signed sums `sigma > 0` (`2B < S`, excluding
  `sigma = 0`) for vanishing coefficients `R_sigma` in dimensions
  `d = 3, 7, 11, 15, 19, 23` (`q = 0, 2, 4, 6, 8, 10`).
- `scan_cancel_14_8.out`: Output of `scan_cancel 14 8` (319,755 lists, 7,078,350
  positive-sum coefficients with `sigma > 0`).
- `scan_cancel_12_9.out`: Output of `scan_cancel 12 9` (293,917 lists, 6,801,106
  positive-sum coefficients with `sigma > 0`).
- `check_scan_cancel.py`: Checks `scan_cancel_14_8.out` and `scan_cancel_12_9.out`,
  verifies the reverse-Bessel identity `D_q(w) = 2 (-1)^q w^(2q)` for `q = 0, ..., 10`
  in exact rational arithmetic, and checks `(1,1,2,3)` at `B = 2`.

## Replay

```sh
python3 -I verify_orders.py
python3 -I check_verify_orders.py verify_orders.out
python3 -I check_scan_cancel.py scan_cancel_14_8.out
python3 -I check_scan_cancel.py scan_cancel_12_9.out
```

To re-run the Rust scans from source:

```sh
rustc -O scan_cancel.rs -o /tmp/scan_cancel
/tmp/scan_cancel 14 8
/tmp/scan_cancel 12 9
```
