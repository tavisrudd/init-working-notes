// One observer for each pair of five sources, 36 values: the case in which two of the five families of blocks contain partitions.
// These two are the rows and the columns of a 6 x 6 square. Exhaustive, in integers, standard library only.
//
// By the lemma on supports made of permutations one of the three other families contains a set S of one of these types:
//   A  six disjoint permutations: a Latin square;
//   C  three disjoint permutations, and six different permutations inside the 18 other cells that cover each of them twice.
// The proof excludes a third type by hand. It is run here too, as a check:
//   B  four disjoint permutations that fill the square outside three 2 x 2 blocks, and the four choices of one diagonal in
//      each of these blocks whose parity is even, or the four whose parity is odd.
// The program lists all of them, up to: A, the names of symbols and the order of rows; B, the position of the three blocks;
// C, the order of columns (first permutation = identity). For each S it lists the set T of all permutations that meet
// every permutation of S in one cell. The two last families are subsets of T, each covers all cells, and members of
// different families meet in one cell. A case is
//   "uncovered"  if some cell lies in no member of T;
//   "no pair"    if T covers, but there are no two subsets T4, T5 of T that both cover all cells and such that every member of
//                T4 meets every member of T5 in one cell;
//   "SURVIVES"   if there are.
// If no case survives there are no five families.
//
// Modes: six      the search
//        five     control, type A for order 5, where the plane of order 5 is a solution
//        smt6     prints the question "are there T4 and T5" for every T that covers, as one SMT-LIB script with a check-sat for each
// Build and run: sh search.sh and sh formulas.sh
use std::collections::BTreeMap;

fn meet(a: u64, b: u64) -> u32 { (a & b).count_ones() }

/// all sets of one cell per row and column, inside `allowed`, that meet each member of `once` in exactly one cell
fn permutations(m: usize, allowed: u64, once: &[u64]) -> Vec<u64> {
    fn go(m: usize, r: usize, cols: u32, set: u64, allowed: u64, once: &[u64], out: &mut Vec<u64>) {
        if r == m {
            if once.iter().all(|&b| meet(b, set) == 1) { out.push(set) }
            return;
        }
        for c in 0..m {
            let cell = 1u64 << (r * m + c);
            if cols >> c & 1 == 1 || allowed & cell == 0 { continue }
            let next = set | cell;
            if once.iter().any(|&b| meet(b, next) > 1) { continue }
            go(m, r + 1, cols | 1 << c, next, allowed, once, out);
        }
    }
    let mut out = vec![];
    go(m, 0, 0, 0, allowed, once, &mut out);
    out
}

fn union(v: impl Iterator<Item = u64>) -> u64 { v.fold(0, |a, b| a | b) }

/// are there T4 inside s4 and T5 inside s5, both covering all cells, with every cross pair meeting in one cell?
fn pair(s4: &[u64], s5: &[u64], full: u64) -> bool {
    let (mut a, mut b) = (s4.to_vec(), s5.to_vec());
    let partners = |x: u64, v: &[u64]| -> Vec<u64> { v.iter().copied().filter(|&y| meet(x, y) == 1).collect() };
    loop {
        // a member whose partners on the other side do not cover cannot be used
        let n = a.len() + b.len();
        a.retain(|&x| union(partners(x, &b).into_iter()) == full);
        b.retain(|&x| union(partners(x, &a).into_iter()) == full);
        if a.len() + b.len() == n { break }
    }
    if union(a.iter().copied()) != full || union(b.iter().copied()) != full { return false }
    // a member x of a that misses some y of b: either x is used, and b shrinks to its partners, or x is not used
    match a.iter().copied().find(|&x| partners(x, &b).len() < b.len()) {
        None => true,
        Some(x) => pair(&a, &partners(x, &b), full) || pair(&a.iter().copied().filter(|&y| y != x).collect::<Vec<_>>(), &b, full),
    }
}

fn verdict(t: &[u64], full: u64) -> &'static str {
    if union(t.iter().copied()) != full { "uncovered" } else if pair(t, t, full) { "SURVIVES" } else { "no pair" }
}

/// all ways to write `target` as a disjoint union of members of `sets` (each once, unordered)
fn exact(sets: &[u64], target: u64, chosen: &mut Vec<u64>, out: &mut dyn FnMut(&[u64])) {
    if target == 0 { out(chosen); return }
    let low = target & target.wrapping_neg();
    for &s in sets.iter().filter(|&&s| s & low != 0 && s & !target == 0) {
        chosen.push(s);
        exact(sets, target & !s, chosen, out);
        chosen.pop();
    }
}

/// all sets of different members of `sets` that cover each cell of `target` exactly twice, each found once
fn double(sets: &[u64], once: u64, twice: u64, target: u64, chosen: &mut Vec<u64>, out: &mut dyn FnMut(&[u64])) {
    if twice == target { out(chosen); return }
    let open = target & !twice;
    let low = open & open.wrapping_neg();                     // the lowest cell that is not covered twice
    let fits = |s: u64, twice: u64| s & low != 0 && s & twice == 0;
    for (i, &s) in sets.iter().enumerate().filter(|&(_, &s)| fits(s, twice)) {
        // covered once: one member is missing, any that fits (the one chosen before does not count: it is in `chosen`)
        if once & low != 0 {
            if chosen.contains(&s) { continue }
            chosen.push(s);
            double(sets, once | s, twice | (once & s), target, chosen, out);
            chosen.pop();
            continue;
        }
        // not covered: choose both members through it, as an unordered pair
        let (once1, twice1) = (once | s, twice | (once & s));
        for &s2 in sets[i + 1..].iter().filter(|&&s2| fits(s2, twice1)) {
            chosen.push(s); chosen.push(s2);
            double(sets, once1 | s2, twice1 | (once1 & s2), target, chosen, out);
            chosen.pop(); chosen.pop();
        }
    }
}

/// Latin squares with first row 0..m-1 and first column 0..m-1, each as the list of its m symbol permutations
fn latin(m: usize, out: &mut dyn FnMut(&[u64])) {
    fn go(m: usize, pos: usize, rows: &mut Vec<u32>, cols: &mut Vec<u32>, sym: &mut Vec<u64>, out: &mut dyn FnMut(&[u64])) {
        if pos == m * m { out(sym); return }
        let (r, c) = (pos / m, pos % m);
        for x in 0..m {
            if (r == 0 && x != c) || (c == 0 && x != r) || rows[r] >> x & 1 == 1 || cols[c] >> x & 1 == 1 { continue }
            rows[r] |= 1 << x; cols[c] |= 1 << x; sym[x] |= 1 << pos;
            go(m, pos + 1, rows, cols, sym, out);
            rows[r] &= !(1 << x); cols[c] &= !(1 << x); sym[x] &= !(1u64 << pos);
        }
    }
    go(m, 0, &mut vec![0; m], &mut vec![0; m], &mut vec![0; m], out)
}

#[derive(Default)]
struct Tally { lines: BTreeMap<String, u64>, hard: Vec<Vec<u64>> }

/// the question for T as an SMT-LIB check in its own scope
fn smt(t: &[u64], m: usize) {
    println!("(push 1)");
    for i in 0..t.len() { println!("(declare-const x{i} Bool)(declare-const y{i} Bool)") }
    for p in 0..m * m {
        for v in ["x", "y"] {
            let c: Vec<String> = (0..t.len()).filter(|&i| t[i] >> p & 1 == 1).map(|i| format!("{v}{i}")).collect();
            println!("(assert (or false {}))", c.join(" "));
        }
    }
    for i in 0..t.len() { for j in 0..t.len() { if meet(t[i], t[j]) != 1 { println!("(assert (or (not x{i}) (not y{j})))") } } }
    println!("(check-sat)\n(pop 1)");
}

fn judge(name: &str, m: usize, support: &[u64], tally: &mut Tally) -> &'static str {
    let full = (1u64 << (m * m)) - 1;
    let t = permutations(m, full, support);
    let v = verdict(&t, full);
    *tally.lines.entry(format!("{name}: {v}, |T| = {}", t.len())).or_insert(0) += 1;
    if v != "uncovered" { tally.hard.push(t) }
    v
}

fn type_a(m: usize, tally: &mut Tally) -> Vec<Vec<u64>> {
    let mut survivors = vec![];
    let mut n = 0;
    latin(m, &mut |sym| {
        n += 1;
        if judge("A", m, sym, tally) == "SURVIVES" { survivors.push(sym.to_vec()) }
    });
    eprintln!("A, order {m}: {n} reduced Latin squares");
    survivors
}

fn type_b(tally: &mut Tally) {
    let full = (1u64 << 36) - 1;
    let cell = |r: usize, c: usize| 1u64 << (6 * r + c);
    // diag[k][e]: one of the two diagonals of the k-th 2 x 2 block
    let diag: Vec<[u64; 2]> = (0..3).map(|k| [cell(2 * k, 2 * k) | cell(2 * k + 1, 2 * k + 1), cell(2 * k, 2 * k + 1) | cell(2 * k + 1, 2 * k)]).collect();
    let holes = union(diag.iter().map(|d| d[0] | d[1]));
    let inside = permutations(6, full & !holes, &[]);
    let mut n = 0;
    exact(&inside, full & !holes, &mut vec![], &mut |d| {
        n += 1;
        for parity in 0..2 {
            let mut support = d.to_vec();
            for e in 0..8usize {
                if e.count_ones() as usize % 2 == parity {
                    support.push(diag[0][e & 1] | diag[1][e >> 1 & 1] | diag[2][e >> 2]);
                }
            }
            assert!(support.len() == 8 && support.iter().all(|b| b.count_ones() == 6));
            judge("B", 6, &support, tally);
        }
    });
    eprintln!("B: {} permutations avoid the three blocks, {n} ways to fill the rest with four", inside.len());
}

fn type_c(tally: &mut Tally) {
    let full = (1u64 << 36) - 1;
    let id = (0..6).map(|r| 1u64 << (7 * r)).sum::<u64>();
    let away = permutations(6, full & !id, &[]);
    let (mut triples, mut covers) = (0u64, 0u64);
    for (i, &d2) in away.iter().enumerate() {
        for &d3 in &away[i + 1..] {
            if d2 & d3 != 0 { continue }
            triples += 1;
            let rest = full & !(id | d2 | d3);
            let inside = permutations(6, rest, &[]);
            double(&inside, 0, 0, rest, &mut vec![], &mut |six| {
                assert!(six.len() == 6);
                covers += 1;
                let mut support = vec![id, d2, d3];
                support.extend_from_slice(six);
                judge("C", 6, &support, tally);
            });
        }
    }
    eprintln!("C: {} permutations without fixed point, {triples} triples, {covers} sets S", away.len());
}

fn show(tally: &Tally) -> bool {
    for (k, v) in &tally.lines { println!("{v:>8}  {k}") }
    tally.lines.keys().any(|k| k.contains("SURVIVES"))
}

fn digits(m: usize, sets: &[u64]) -> String {
    // the square whose cell shows the numbers of the sets through it
    (0..m).map(|r| (0..m).map(|c| (0..sets.len()).filter(|&i| sets[i] >> (r * m + c) & 1 == 1)
        .map(|i| (b'a' + i as u8) as char).collect::<String>()).collect::<Vec<_>>().join(" ")).collect::<Vec<_>>().join(" / ")
}

fn six(as_smt: bool) {
    let mut tally = Tally::default();
    type_a(6, &mut tally);
    type_b(&mut tally);
    type_c(&mut tally);
    if as_smt { tally.hard.iter().for_each(|t| smt(t, 6)); return }
    println!("{}", if show(&tally) { "SOME CASE SURVIVES" } else { "no case survives: no five families" });
}

fn five() {
    let mut tally = Tally::default();
    let s = type_a(5, &mut tally);
    show(&tally);
    for sym in s {
        let left = permutations(5, (1 << 25) - 1, &sym);
        let mut parts: Vec<Vec<u64>> = vec![];
        exact(&left, (1u64 << 25) - 1, &mut vec![], &mut |p| parts.push(p.to_vec()));
        for (i, p) in parts.iter().enumerate() {
            for q in &parts[i + 1..] {
                if p.iter().all(|&b| q.iter().all(|&c| meet(b, c) == 1)) {
                    println!("SOLUTION order 5: {} | {} | {}", digits(5, &sym), digits(5, p), digits(5, q));
                    return;
                }
            }
        }
    }
    println!("no solution");
}

fn main() {
    match std::env::args().nth(1).as_deref() {
        Some("six") => six(false),
        Some("smt6") => six(true),
        Some("five") => five(),
        _ => eprintln!("two_partitions six | five | smt6"),
    }
}
