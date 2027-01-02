"""Which paired measurements to show first. Units describe a complete timed call."""
from dataclasses import dataclass


@dataclass(frozen=True)
class Study:
    slug: str
    topic: str
    title: str
    takeaway: str
    featured: str
    unit: str
    problem: str
    arms: tuple
    rows: tuple
    note: str
    special: int = 0


def cases(prefix, labels):
    return tuple((prefix+str(i), f"{i:,}") for i in labels)


STUDIES = [
    Study("attention", "Streaming", "Reversible softmax attention",
          "Measure when a compact summary repays the cost of building and editing a history.",
          "1,256 bytes", "mutable state for 131,072 records",
          "Queries after 100,000 edits", ("moment","Integer moments","tile","Packed AVX-512"),
          cases("workload-", [128,512,1024]),
          "Both methods start empty, insert 131,072 records and apply all edits. Their time ranges overlap at 512 queries."),
    Study("filter", "Inference", "Exact state reduction in hidden Markov filters",
          "Check transition and emission laws before replacing a full filter with group probabilities.",
          "10.5×", "at 384 states and 1,024 steps",
          "Observations at 384 states", ("reduced","96 groups","full","384 states"),
          cases("cold-dense-384-96-", [1,4,16,64,1024]),
          "Both clocks include setup. The grouped path checks every transition block. A single observation favors the full filter."),
    Study("word-risk", "Testing", "Exact error probabilities for hidden sources",
          "Use integer bounds to decide when a group of words can be scored together.",
          "29 symbols", "first error below 10% on pair 2",
          "Word length for pair 2", ("boxes","Grouped","cartesian","Direct pairs"),
          cases("source-2-", [12,16,20,24,28]),
          "Both methods build their own word halves. Direct pairs use 128-bit arithmetic above length 20. The grouped method can still require exponential work."),
    Study("overlap", "Sketches", "Testing for shared keys at unknown load",
          "Separate the cost of inferring load from the effect of register layout on error.",
          "2.03%", "worst observed split plug-in error at 1,024 buckets and 8 bits",
          "Buckets per pair of arrays", ("plugin","Plug-in","profile","Profile search"),
          cases("classify-", [1024,4096,16384,65536]),
          "Each batch classifies 128 prepared pairs of arrays. Both infer the load. The estimates need not agree on each draw."),
    Study("network", "Procurement", "Minimum-cost networks after link failures",
          "Find the cheapest links that survive two failures and measure what a greedy rule leaves on the table.",
          "192 / 192", "optimum prices matched HiGHS",
          "Links with two allowed failures", ("search","Exact search","reverse_delete","Greedy"),
          tuple((f"links-{n}-{m}-2",str(m)) for n,m in [(5,12),(6,16),(7,20),(8,24),(9,28),(10,32)]),
          "Times cover 16 networks. Greedy is faster. It costs more on 77 of the 192 one- and two-loss fixtures."),
    Study("duels", "Selection", "Exact sampling under unequal preferences",
          "Test whether skipping redundant comparisons preserves the law as one candidate becomes dominant.",
          "2,016 calls", "exact expectation at 64 candidates",
          "Relative strength of candidate zero", ("skip","Skip equal labels","all","Query every draw"),
          cases("strength-", [1,8,64]),
          "The clocks cover 256 independent draws with a local simulated oracle. The law check uses 65,536 draws per condition."),
    Study("randomization", "Inference", "False positives from balanced treatment redraws",
          "Count assignments exactly to see when a nominal five percent test rejects too often.",
          "1 in 7", "false-positive probability with five responders among eight units",
          "Units per study", ("prefix","Cumulative counts","direct","Direct sum"),
          tuple((f"grid-{n}",f"{n} units · {128 if n<=24 else 8} grids") for n in [12,24,48,80,120]),
          "Both compute the same balanced p-value. Batch sizes change at 48 units. A faster evaluation does not fix an invalid test."),
    Study("reconstruction", "Inference", "Reconstruction after losing the common bias",
          "Bound the worst-case error of a count distribution over a continuum of Bernoulli laws.",
          "3,269 rows", "checked out of 32,769 at 1,024 trials",
          "Bernoulli trials", ("adaptive","Adaptive check","grid","Full grid"),
          cases("verify-", [32,128,512,1024]),
          "These times cover only integer verification of the proposed solution. The search and total costs appear below."),
    Study("phasors", "Random walks", "Moment recurrences for repeated step lengths",
          "Find when the full recurrence loses to a shared power combined with FLINT.",
          "42.74 ms", "through order 100,000 with 50 copies each",
          "Copies each of lengths 1 and 2", ("hybrid","Shared power + FLINT","flint_reuse","FLINT reuse"),
          tuple((f"walk-{i}-100000",str(m)) for i,m in enumerate([1,2,4,8,16,50])),
          "Both methods reuse one power at multiple scales. Timings include setup and output. The comparison uses exact residues at one prime."),
    Study("laplace", "Adaptive design", "Laplace recovery in measurement batches",
          "Trade off the number of paid measurements against the cost of redesigning an experiment.",
          "7,776 probes", "versus 2,553,645 at log support 24",
          "Log support bound", ("front","Two batches","one","One batch"),
          cases("base-", [4,12,24]),
          "Both methods use the same rounded oracle and target. The local timing cost excludes external measurement latency."),
    Study("quadrature", "Numerical integration", "Positive quadrature after node loss",
          "Separate a proof of infeasibility from a positive numerical solution and an unresolved case.",
          "327 / 384", "cases decided before the LP",
          "Degree and sample sizes", ("screen_and_solve","Smaller sample","screen_and_solve","Larger sample"),
          tuple(((f"decide-{k}-{h}-75-{a}",f"decide-{k}-{h}-200-{b}"),f"k={k} · {a:,} / {b:,} nodes") for k,h,a,b in
                [(16,4,129,343),(32,5,322,858),(64,8,919,2450),(256,16,6384,17023)]),
          "These are different sample sizes, not competing methods. Smaller samples fail the gap test quickly. Batches contain 32 instances through degree 64 and four at 256."),
    Study("fixed-overlap", "Sketches", "Fixed-load overlap detection",
          "Measure how often a six-bit sketch separates two overlap fractions as storage grows.",
          "0 / 8,192", "misses observed in each class at the largest size",
          "Buckets", ("a","Geometric skips","b","Direct scan"),
          cases("", [1024,16384,131072]),
          "This comparison measures the simulation of random keys. Arbitrary real streams still require processing each key.",4),
    Study("channels", "Experimental design", "Backup channels for a target information gap",
          "Choose a purchase plan that still meets the target after losing one channel.",
          "0.265 ms", "for 65,536 mixed decisions",
          "Decisions", ("a","Direct rule","b","Corner search"),
          cases("", [256,4096,65536]),
          "The prices and gap model are fixed. Both rules must return the same decision on the tested grid.",5)
]
