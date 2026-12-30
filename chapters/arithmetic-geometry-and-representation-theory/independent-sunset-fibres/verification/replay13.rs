// Exact projective torus counts of the six-label (1,2,3,4,10,12) witness.
// Integer character histograms, no modular Fourier roots or CRT.
// Each field of order 13^k is F_13[Z] with relation Z^k = sum h_i Z^i.
const P: usize = 13;
fn main() {
    let mut q = 1usize;
    for h in [2, 24, 32, 201, 32, 193] {
        q *= P;
        let top = q / P;
        let mut ip = vec![0usize; q];
        let mut x = 1;
        for j in 0..q - 1 {
            assert_eq!(ip[x], 0);
            ip[x] = j + 1;
            let mut z = x % top * P;
            let mut a = h;
            let mut t = 0;
            for b in (0..q.ilog(13)).rev() {
                let i = P.pow(q.ilog(13) - 1 - b);
                t += i * ((z % P + (x / top) * (a % P)) % P);
                z /= P;
                a /= P;
            }
            x = t;
        }
        assert_eq!(x, 1);
        // Find constant digits by indexing the inverse exponent.
        let mut inverse_digit = vec![0usize; q - 1];
        for y in 1..q {
            inverse_digit[(q - ip[y]) % (q - 1)] = y % P;
        }
        // Begin with the negative constant digit of the inverse.
        // Each partial histogram counts at most q - 1 field elements.
        assert!(q <= i32::MAX as usize);
        let mut a = vec![[0i32; P]; q];
        for y in 1..q {
            a[y][(P - inverse_digit[ip[y] - 1]) % P] = 1;
        }
        drop(ip);
        drop(inverse_digit);
        // Add the negative digit dot product, one coordinate at a time.
        let mut stride = 1;
        while stride < q {
            for start in 0..q {
                if start / stride % P != 0 {
                    continue;
                }
                let mut res = [[0i32; P]; P];
                for i in 0..P {
                    for j in 0..P {
                        for l in 0..P {
                            res[j][(l + P * P - i * j) % P] += a[start + i * stride][l];
                        }
                    }
                }
                for j in 0..P {
                    a[start + j * stride] = res[j];
                }
            }
            stride *= P;
        }
        assert_eq!(a[0][0] + 1, a[0][1]);
        // Group scalar multiples. Choose first nonzero digit one or two.
        let mut total = [0i128; P];
        for base in 1..q {
            let mut b = base;
            while b % P == 0 {
                b /= P;
            }
            if b % P != 1 && b % P != 2 {
                continue;
            }
            let mut hist = [0i128; P];
            hist[0] = 1;
            for u in [1, 2, 3, 4, 10, 12] {
                let mut idx = 0;
                let mut v = base;
                let mut j = 1;
                while v > 0 {
                    idx += ((v % P) * u % P) * j;
                    j *= P;
                    v /= P;
                }
                assert_eq!(a[idx].iter().sum::<i32>(), (q - 1) as i32);
                // A constant vector evaluates to zero at a primitive 13th root.
                let mut next = [0i128; P];
                for i in 0..P {
                    for l in 0..P {
                        let v = (a[idx][l] - a[idx][0]) as i128;
                        assert!(v.abs() < 10000);
                        next[(i + l) % P] += hist[i] * v;
                    }
                }
                hist = next;
            }
            for i in 0..P {
                total[i] += hist[i];
            }
        }
        // Sum all twelve conjugates, then divide by two.
        // Each square occurs twice among the twelve conjugating scalars squared.
        let q = q as i128;
        let u = 12 * total[0] - total[1..].iter().sum::<i128>();
        assert_eq!(u % 2, 0);
        let tor = (q - 1).pow(5) + 2 + u / 2;
        assert_eq!(tor % (q * q), 0);
        let n = tor / (q * q);
        let t = q.pow(3) - 5 * q.pow(2) + 5 * q - 19 - n;
        println!("q {} N {} t {}", q, n, t);
    }
}
