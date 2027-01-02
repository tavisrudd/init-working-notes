use super::source::*;
const UNIT: u64 = 1 << 28;
const LEAF: usize = 8;
struct Point {
    raw: Vector,
    low: Vector,
}
struct Node {
    lower: Vector,
    upper: Vector,
    sum: Vector,
    start: usize,
    end: usize,
    children: Option<[usize; 2]>,
}
struct Tree {
    nodes: Vec<Node>,
    data: Vec<Point>,
}
impl Tree {
    fn build(input: Vec<Vector>) -> Self {
        let mut tree = Self {
            nodes: Vec::with_capacity((input.len() / LEAF * 2).max(1)),
            data: input
                .into_iter()
                .map(|raw| {
                    let sum = raw.iter().sum::<u64>();
                    assert!(sum > 0);
                    let low = raw.map(|x| ((x as u128 * UNIT as u128) / sum as u128) as u64);
                    Point { raw, low }
                })
                .collect(),
        };
        tree.split(0, tree.data.len());
        tree
    }
    fn split(&mut self, start: usize, end: usize) -> usize {
        let mut lower = [UNIT; 4];
        let mut upper = [0; 4];
        let mut sum = [0; 4];
        for x in &self.data[start..end] {
            for i in 0..4 {
                lower[i] = lower[i].min(x.low[i]);
                upper[i] = upper[i].max(x.low[i] + 1);
                sum[i] += x.raw[i];
            }
        }
        let idx = self.nodes.len();
        self.nodes.push(Node {
            sum,
            lower,
            upper,
            start,
            end,
            children: None,
        });
        if end - start > LEAF {
            let axis = (0..4).max_by_key(|&i| upper[i] - lower[i]).unwrap();
            let mid = (start + end) / 2;
            self.data[start..end].select_nth_unstable_by_key(mid - start, |v| v.low[axis]);
            let kids = [self.split(start, mid), self.split(mid, end)];
            self.nodes[idx].children = Some(kids)
        }
        idx
    }
}
#[derive(Default)]
pub struct Visits {
    pub blocks: u64,
    pub explicit: u64,
}
#[inline]
fn side(x: Vector, y: Vector, i: usize) -> u64 {
    x[i] * y[i] + x[i + 1] * y[i + 1]
}
fn visit(a: &Tree, b: &Tree, i: usize, j: usize, stats: &mut Visits) -> u128 {
    let x = &a.nodes[i];
    let y = &b.nodes[j];
    stats.blocks += 1;
    if side(x.upper, y.upper, 0) <= side(x.lower, y.lower, 2)
        || side(x.upper, y.upper, 2) <= side(x.lower, y.lower, 0)
    {
        return dot(x.sum, y.sum);
    }
    if x.end - x.start >= y.end - y.start {
        if let Some([l, r]) = x.children {
            return visit(a, b, l, j, stats) + visit(a, b, r, j, stats);
        }
    }
    if let Some([l, r]) = y.children {
        return visit(a, b, i, l, stats) + visit(a, b, i, r, stats);
    }
    let mut total = 0;
    stats.explicit += ((x.end - x.start) * (y.end - y.start)) as u64;
    for u in &a.data[x.start..x.end] {
        for v in &b.data[y.start..y.end] {
            total += dot(u.raw, v.raw)
        }
    }
    total
}
pub fn overlap(p: &Pair, n: usize) -> (u128, Visits) {
    split_at(p, n, n / 2)
}
pub fn split_at(p: &Pair, n: usize, at: usize) -> (u128, Visits) {
    assert!(at <= n && at <= 19 && n - at <= 19);
    let a = Tree::build(vectors::<false>(p, at));
    let b = Tree::build(vectors::<true>(p, n - at));
    let mut visits = Visits::default();
    let result = visit(&a, &b, 0, 0, &mut visits);
    (result, visits)
}
