// Single threaded audit. No timing claims, logging or formatting in the measured region.
#![allow(dead_code)]
use std::alloc::{GlobalAlloc, Layout, System};
use std::hint::black_box;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
mod random;
mod attention {
    use super::random;
    pub mod input;
    pub mod moments;
}
mod duels {
    use super::random;
    pub mod model;
    pub mod study;
    pub mod tree;
}
mod filter {
    pub mod kernel;
    pub mod model;
}
mod laplace {
    pub mod oracle;
    pub mod plan;
}
mod network {
    use super::random;
    pub mod graph;
    pub mod solve;
}
mod overlap {
    pub mod layout;
    pub mod profile;
}
mod phasors {
    pub mod recurrence;
}
mod quadrature {
    use super::random;
    pub mod gaps;
    pub mod weights;
}
mod randomization {
    pub mod tails;
}
mod reconstruction {
    pub mod blocks;
    pub mod search;
}
#[path = "word-risk/source.rs"]
mod source;
#[path = "word-risk/tree.rs"]
mod tree;

static CALLS: AtomicUsize = AtomicUsize::new(0);
static BYTES: AtomicUsize = AtomicUsize::new(0);
fn record(size: usize) {
    CALLS.fetch_add(1, Relaxed);
    BYTES.fetch_add(size, Relaxed);
}
struct Count;
#[global_allocator]
static COUNTER: Count = Count;
// Safety: forward exactly the caller's pointer, layout and size to System.
// Counter updates involve only atomics and cannot recurse into the allocator.
unsafe impl GlobalAlloc for Count {
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        record(l.size());
        unsafe { System.alloc(l) }
    }
    unsafe fn alloc_zeroed(&self, l: Layout) -> *mut u8 {
        record(l.size());
        unsafe { System.alloc_zeroed(l) }
    }
    unsafe fn realloc(&self, p: *mut u8, l: Layout, n: usize) -> *mut u8 {
        record(n);
        unsafe { System.realloc(p, l, n) }
    }
    unsafe fn dealloc(&self, p: *mut u8, l: Layout) {
        unsafe { System.dealloc(p, l) }
    }
}
fn audit<T>(study: &str, operation: &str, expect_zero: bool, f: impl FnOnce() -> T) -> T {
    CALLS.store(0, Relaxed);
    BYTES.store(0, Relaxed);
    let result = black_box(f());
    let calls = CALLS.load(Relaxed);
    let bytes = BYTES.load(Relaxed);
    println!("{study},{operation},{calls},{bytes}");
    if expect_zero {
        assert_eq!(calls, 0, "{study} {operation}");
    }
    result
}
fn main() {
    println!("study,operation,requests,requested_bytes");
    let mut a = audit("attention", "new", false, || {
        attention::moments::Summary::new::<2>(1e-6)
    });
    let item = attention::input::Item {
        key: [0.1, 0.2],
        value: 0.75,
    };
    audit("attention", "insert_query_delete", true, || {
        a.edit(black_box(item), 1);
        let value = a.query([0.2, 0.3]);
        a.edit(black_box(item), -1);
        black_box(&a);
        value
    });
    for (i, name) in duels::study::METHODS.iter().enumerate() {
        audit("duels", name, true, || duels::study::simulate(i, 4, 64));
    }
    let model = filter::model::Model::fixture(96, 4, false);
    let reduced = audit("filter", "reduce", false, || model.reduce(4).unwrap());
    let mut filter = audit("filter", "prepare", false, || {
        filter::kernel::Filter::prepare(&reduced, false)
    });
    let start = filter::model::initial(96);
    let obs = filter::model::observations(1024);
    audit("filter", "run_1024", true, || filter.run(&start, &obs));
    let layout = overlap::layout::Layout::new(8, "split");
    let left: Vec<_> = (0..1024)
        .map(|i| layout.quantize((i as f64 + 0.5) / 1024.))
        .collect();
    let mut right = left.clone();
    right.rotate_left(23);
    audit("overlap", "tie", true, || layout.tie(&left, &right));
    let counts = audit("overlap", "count", true, || {
        overlap::profile::Counts::new(&layout, &left, &right)
    });
    audit("overlap", "plug_in", true, || counts.plug_in());
    audit("overlap", "profile", true, || counts.decision());
    let walk = phasors::recurrence::WALKS[2];
    let inv = audit("phasors", "inverses", false, || {
        phasors::recurrence::inverses(100000)
    });
    let mut out = vec![0; 100001];
    let mut state = vec![0; walk.size()];
    audit("phasors", "symmetric", true, || {
        phasors::recurrence::symmetric(walk, &mut out, &inv, &mut state);
        black_box(&out);
    });
    let g = network::graph::Market::generate(10, 32, 2, 0);
    audit("network", "solve", true, || {
        network::solve::solve(&g).unwrap()
    });
    let design = audit("randomization", "design", true, || {
        randomization::tails::Design::new(120)
    });
    audit("randomization", "risks", true, || {
        randomization::tails::risks(&design, 60)
    });
    let mut work = audit("quadrature", "prepare", false, || {
        quadrature::weights::Work::new(512, 8)
    });
    let mut data = vec![0; 512];
    quadrature::gaps::sample(&mut data, 7712);
    data.sort_unstable();
    audit("quadrature", "solve", true, || work.solve(&data));
    audit("word-risk", "overlap_28", false, || {
        tree::overlap(&source::CASES[0], 28)
    });
    let model = laplace::oracle::Model::new(192, 0);
    let surface = audit("laplace", "build", false, || {
        laplace::plan::Surface::build(&model, 192, 7)
    });
    audit("laplace", "query", true, || surface.query(0.2, 0.3));
    let mut b = audit("reconstruction", "blocks", false, || {
        reconstruction::blocks::Blocks::new(1024)
    });
    let mut work = audit("reconstruction", "prepare", false, || {
        reconstruction::search::Search::new(b.n, 24)
    });
    audit("reconstruction", "radius", true, || {
        let (r, path) = work.solve(&mut b, true).unwrap();
        black_box(path);
        r
    });
}
