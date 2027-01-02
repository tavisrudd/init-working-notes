"""Purpose, measured operation and reading routes for the experiment directory."""

# Standalone papers use repository slugs. Chapter codes resolve in the volume index.
NATIVE_CONTEXT = {
    "fixed-overlap": (
        "A sketch summarizes two sets in a fixed number of buckets. How many buckets does it need to tell two overlap rates apart?",
        "Both simulators count buckets with no hit above a threshold. One flips a coin for every key. The other samples geometric waiting times between hits. Processing real keys still requires reading them all.",),
    "laplace": (
        "Using the first measurements to place the second batch cuts the number of probes from 2,553,645 to 7,776 at the same error target.",
        "Recover a surface from rounded Laplace transform values. The first batch brackets changes along each axis, then the second fills a smaller grid. The baseline measures the full grid at once.",),
    "channels": (
        "Choose the cheapest subset of three channels that meets a target information gap even after one failure.",
        "For each purchase decision, solve two inequalities directly or check candidate combinations one by one. The benchmark times 65,536 decisions with the same prices.",),
    "randomization": (
        "With five responders among eight units, the nominal 5% test rejects a true null one time in seven. Exact counting exposes the excess.",
        "For binary outcomes, count assignments at least as extreme as the observed split. Cumulative counts reuse partial sums across cutoffs. Direct summation starts again at each cutoff.",),
    "filter": (
        "If only group probabilities matter, an exact reduction from 384 states to 96 groups can cut the cost of filtering a sequence.",
        "Compute the observation likelihood and group probabilities. The forward algorithm on the lumped chain first checks that states in each group agree on emissions and transitions between groups, then updates 96 probabilities instead of 384.",),
    "reconstruction": (
        "Bound the worst-case error of a replacement distribution for missing binary data. At 1,024 trials, the verifier checks 3,269 of 32,769 rows.",
        "Check a proposed distribution for the number of successes under any common bias. The adaptive verifier bounds whole ranges at once. The full verifier checks every grid row.",),
    "word-risk": (
        "How many observations distinguish two hidden sources? For the second pair, the minimum classification error first falls below 10% at 29 symbols.",
        "For each possible word, the smaller of its two probabilities contributes to classification error. The grouped method sums blocks of words whenever the same source wins throughout a block.",),
    "overlap": (
        "Estimate whether two streams share 1/16 or 1/8 of their elements without knowing the stream sizes. Fitting the size once saves time but can change the decision.",
        "Classify each pair of register arrays as 1/16 or 1/8 overlap. The plug-in rule estimates the load once. Profile search fits it separately under each hypothesis. Compare error as well as time.",),
    "phasors": (
        "High moments give more weight to large displacements. Repeated step lengths make it practical to compute the sequence through order 100,000.",
        "Compute moments of squared displacement for steps at random angles. Repeated lengths share a polynomial power. The chart compares two ways to reuse it, returning the same residues modulo one prime.",),
    "attention": (
        "After 100,000 edits, direct attention wins at 128 queries. At 1,024 queries, reusing a summary more than repays its setup cost.",
        "Direct softmax attention revisits stored keys for every query. Integer moments summarize the keys and values so edits can be reversed by subtraction. Both timings include all updates and target absolute error of 0.000001.",),
    "duels": (
        "Sample one of 64 candidates with probability proportional to strength. Skipping redundant duels cuts expected calls from 3,969 to 2,016.",
        "Random duels merge candidate labels until one remains. If two labels already agree, the outcome cannot change the sample. The benchmark counts saved calls and times simulated draws.",),
    "network": (
        "Greedy removal is faster but costs more in 77 of 192 cases. For the timed networks, exact optimization cuts total cost from 8,341 to 7,999.",
        "Find a cheapest set of links that keeps every site connected after failures. Branch and bound over graph cuts certifies the minimum. Greedy removal drops expensive links when connectivity permits and can leave a costlier network.",),
    "quadrature": (
        "Can positive weights still integrate every required frequency after nodes disappear? A gap test settles 327 of 384 cases before linear programming.",
        "After removing nodes, a long empty arc proves failure. Remaining cases go to a linear program. The chart varies the number of nodes under the same procedure.",),
}

LIVE_CONTEXT = {
    "score-selection": "For 32 prediction scores, how much calibration data guarantees a finite cutoff at 90% coverage?",
    "cross-conformal": "With limited data, the coverage correction can determine whether a prediction interval gives any useful bound.",
    "streaming-matching": "An edge enters the matching only if both endpoints select it. The tournament gains weight on a cycle and loses on a path.",
    "pairwise-sampling": "Two candidates with identical labels can skip a duel without changing the final sample. How many comparisons does that save?",
}

# A direct reference states what the calculation uses. Background links
# identify the narrower connection when the timed example differs.
RESULTS = {
    'fixed-overlap': ('rare-overlap-sketches','prop:six','Proposition 5.1 · A six-bit register'),
    'laplace': ('adaptive-laplace-recovery','lem:brackets','Lemma 2.1 · Locating the drops'),
    'channels': ('tropical-missing-information','tm-portfolio','Proposition 1.2 · The price of a backup'),
    'randomization': ('A25','thm:exact-schemes','Valid schemes'),
    'filter': ('B17','thm:block-law','The law of the block, uniformly in time'),
    'reconstruction': ('ordered-reconstruction','thm:binomial','Theorem 2.1 · Partition formula for binomial laws'),
    'word-risk': ('A125','','Hidden Markov testing exponents'),
    'overlap': ('rare-overlap-sketches','tm-range','Theorem 1.1 · Testing with unknown load'),
    'phasors': ('phasor-recurrences','thm:width','Theorem 1.1 · Recurrence width'),
    'attention': ('editable-softmax-attention','lem:round','Lemma 3.1 · Reversible moments'),
    'duels': ('A37','cor:uniform-pairs','Uniform pairs and expected duel counts'),
    'network': ('surviving-multiple-losses','thm:selection','Theorem 1.1 · Minimum price under simultaneous failures'),
    'quadrature': ('random-circle-quadrature','lem:sign','Lemma 2.1 · Sign test'),
    'score-selection': ('A57','cor:harmonic-factor','The factor at every level'),
    'cross-conformal': ('A56','cor:safe-level','Which level to use'),
    'streaming-matching': ('B14','thm:mutual-picks','Mutual picks'),
    'pairwise-sampling': ('A37','cor:uniform-pairs','Uniform pairs and expected duel counts'),
    'races': ('A32','thm:adaptive-pilot','Adaptive pilot for posterior races'),
    'mixture': ('A31','prop:mixtures','Mixtures'),
    'sample': ('A30','thm:main','Exact samples at every temperature'),
    'agreement': ('C24','thm:uniform','Equally likely states'),
    'cooling': ('A30','thm:poisson-path','Exact samples at every temperature, and how often they change'),
    'occupancy': ('A21','thm:reading','Reading the reported number'),
    'stream': ('B11','thm:streaming-compile','One-pass, mergeable, and turnstile streaming compilation'),
    'curiosity': ('A40','thm:shannon','Uniqueness of Shannon entropy, from adjacent transitions'),
    'priors': ('A2','thm:normal-gain','The gain exceeds its spectral value'),
    'trees': ('A24','thm:tree-rule','An exact gain on every tree'),
    'chains': ('A33','prop:linear-estimator','Signed averages'),
    'anneal': ('A28','thm:ais','Annealed importance sampling, every ladder and all run times'),
    'temper': ('A26','prop:acceptance','Exchange acceptance'),
    'machines': ('A44','thm:open-reading','Never certain'),
    'evidence': ('A15','thm:negative-size','Evidence at negative sample size counts'),
    'trace': ('balanced-trace-decoding','thm:clean','Theorem 3.1 · Exact number of correct bits needed'),
    'repair': ('B17','thm:reversible-rounding','Reversible rounding under a ratio condition'),
    'circle': ('A98','thm:growth','When the gap test fails'),
    'duel-cost': ('A82','thm:cost','Exact sampling from uniform pairs'),
    'score-race': ('A57','thm:race-bound','The best of k scores against a race'),
}
BACKGROUND={'filter','word-risk','randomization','overlap','phasors','network','repair','curiosity','evidence','sample','mixture','occupancy','stream','circle','duel-cost'}

# Family names are stable across changes in the displayed order.
SCALE = {
    'Deletion LP': ('How large can a code be if a bit disappears? Symmetry reduction by reversal and complementation shrinks the linear program used to bound that size.',None),
    'Paired signs': ('A paired sign-flip permutation test asks whether the observed difference is significant at 5%. Bounds on sign assignments can settle the test before counting every possible sum.',None),
    'Markov repair': ('A modeller wants to merge states without changing how probability flows between groups. An orthogonal projection enforces lumpability using block averages. A negative entry rules out this repair.', 'repair'),
    'Positive integrals': ('For repeated queries on the same distribution, Chebyshev moments can bound the answer without summing over every point again.',None),
    'Distant moment': ('When a wave model needs one high moment, multiplying recurrence steps in blocks can skip a long sequence of individual updates.', 'phasors'),
    'Balanced traces': ('Recover the signs of a matrix from indirect measurements. Local identities replace a general matrix inversion step in decoding clean readings.', 'trace'),
    'Skewness moments': ('To study how asymmetric a sample can look by chance, compute its even moments. Power sums combine repeated terms before exact arithmetic becomes expensive.',None),
    'Exact rebinning': ('Analysts compress a sorted histogram into a few groups. The SMAWK algorithm finds row minima in the dynamic program and skips candidate cuts while retaining the best grouping for a fixed projection.',None),
    'Posterior races': ('To draw a model from its posterior probability, run competing random trials. A pilot sample helps decide which observations to process first.', 'races'),
    'Mixture likelihood': ('A statistician fitting a Gaussian mixture tries many proportions on the same data. Chebyshev polynomials approximate each likelihood without rereading every observation.', 'mixture'),
    'Singular posterior': ('Draw a pair of dependent parameters. Sampling one coordinate conditional on the other can avoid rejected draws from the whole square.', 'sample'),
    'Bayesian agreement': ('How many announcements do two observers need to agree? On a line of possible states, updating the ends of an interval replaces repeated scans of the states.', 'agreement'),
    'CV+ intervals': ('A prediction service needs two endpoints from many held-out errors. A histogram locates the required ranks without sorting all the errors.', 'cross-conformal'),
    'Cooling paths': ('To see how a fitted model changes as the data get more weight, sample a whole path. Skip candidates that cannot become the next selected model.', 'cooling'),
    'Cluster occupancy': ('A fitted mixture may use only one component. An incomplete beta function with a bounded tail sum computes that posterior probability for paired observations without a long recurrence.', 'occupancy'),
    'Streaming mixture': ('A rolling estimate of mixture proportions must forget expired observations. Update summary coefficients as the window moves and reuse them across trial weights.', 'stream'),
    'Bayesian curiosity': ('Which arm would teach an experimenter more on the next trial? Compare the expected reduction in uncertainty directly or reuse a table of values.', 'curiosity'),
    'Predictive priors': ('Before choosing a prior for covariance prediction, compare expected prediction loss. A formula using endpoint values avoids a sum at each dimension.', 'priors'),
    'Gaussian trees': ('For variables connected by a tree, shrinking the estimated precision matrix can reduce estimation error. The timing measures the work needed to obtain that improvement.', 'trees'),
    'Short chains': ('When simulations can run in parallel, can many short runs estimate an average reliably? Signed weights reuse early samples that a burn-in rule discards.', 'chains'),
    'Annealing': ('To estimate a normalizing constant, choose how quickly to cool. Annealed importance sampling trades CPU time per path against the relative variance of its weights.', 'anneal'),
    'Tempering': ('A sampler needs to move between temperatures. In simulated tempering, the temperature ladder controls how quickly it forgets its starting level.', 'temper'),
    'Filter existence': ('Can a finite prediction machine represent Bayesian beliefs that stay positive? For reset machines, comparing average costs around cycles avoids tracking every pair of states.', 'machines'),
    'Logistic evidence': ('For a stream of binary observations, update the accumulated model evidence after every outcome. Reusing log values saves repeated evaluations.', 'evidence'),
    'Sequential decisions': ('An experiment must update model evidence, estimate the value of another observation and choose an arm. One pass can share the calculations.', 'curiosity'),
    'ROPE split tests': ('An experiment owner needs the chance that a change helps, hurts or is too small to matter. Integrate the two conversion-rate distributions across those three regions.',None),
    'Bandit allocation': ('A product team must decide where the next visitor goes. Compare random tie breaking for small differences with standard Thompson sampling and equal traffic.',None),
}

# The method keys used by the recorded CSVs remain unchanged.
METHODS = {
    'attention': ('Reversible moments','Direct softmax (AVX-512)'),
    'filter': ('Forward algorithm · 96 groups','Forward algorithm · 384 states'),
    'word-risk': ('Block summation','Pairwise summation'),
    'overlap': ('Plug-in estimate','Profile likelihood'),
    'network': ('Branch and bound','Reverse-delete heuristic'),
    'duels': ('Skip equal labels','Query every pair'),
    'randomization': ('Cumulative sums','Direct summation'),
    'reconstruction': ('Adaptive verification','Full grid search'),
    'phasors': ('Shared polynomial power + FLINT','FLINT with power reuse'),
    'laplace': ('Two-stage adaptive sampling','Fixed grid'),
    'quadrature': ('Smaller sample','Larger sample'),
    'fixed-overlap': ('Geometric waiting times','Bernoulli trials'),
    'channels': ('Direct inequalities','Corner enumeration'),
}

TITLES = {
    'fixed-overlap':'Simulation of set overlap at a known load',
    'attention':'Softmax attention with insertions and deletions',
    'filter':'Hidden Markov model filtering by state aggregation',
    'word-risk':'Bayes error for two hidden Markov models',
    'network':'Minimum-cost survivable network design',
    'randomization':'Type I error in randomization tests',
    'reconstruction':'Minimax reconstruction of a binomial distribution',
    'overlap':'Estimation of set overlap at unknown load',
    'duels':'Exact sampling from pairwise comparisons',
    'phasors':'High-order moments of a planar random walk',
    'laplace':'Adaptive sampling of a Laplace transform',
    'quadrature':'Positive quadrature on the circle after node removal',
    'channels':'Minimum-cost channel selection under failure',
}

HMM=('Stan · Hidden Markov models','https://mc-stan.org/docs/functions-reference/hidden_markov_models.html')
PERM=('SciPy · Permutation tests','https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.permutation_test.html')
LP=('SciPy · Linear programming','https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.linprog.html')
TS=('Russo et al. · A Tutorial on Thompson Sampling','https://arxiv.org/abs/1707.02038')
REFERENCES={
    'filter':HMM,'word-risk':HMM,'randomization':PERM,'quadrature':LP,
    'fixed-overlap':('SciPy · Geometric distribution','https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.geom.html'),
    'Exact rebinning':('Aggarwal et al. · SMAWK matrix search','https://research.ibm.com/publications/geometric-applications-of-a-matrix-searching-algorithm'),
    'Positive integrals':('NIST · Chebyshev approximation','https://dlmf.nist.gov/3.11'),
    'Skewness moments':('SciPy · Sample skewness','https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.skew.html'),
    'ROPE split tests':('SciPy · Beta distribution','https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.beta.html'),
    'Deletion LP':LP,'Paired signs':PERM,'Bandit allocation':TS,
    'split-test':TS,
    'duels':('Fotakis, Kalavasis & Tzamos · Algorithm 1','https://arxiv.org/abs/2211.12868'),
    'pairwise-sampling':('Fotakis, Kalavasis & Tzamos · Algorithm 1','https://arxiv.org/abs/2211.12868'),
}

def routes(root,codes):
    import re
    from html import escape
    catalog=(root.parent/'theorems.html').read_text()
    numbers=dict(re.findall(r'<tr id="([^"]+)" data-kind="[^"]+"><td><a [^>]+>([^<]+)</a>',catalog))
    links={}
    for key,(code,label,title) in RESULTS.items():
        if code in codes:
            slug=codes[code]
            landing=(root.parent/'chapter'/slug/'index.html').read_text()
            part=re.search('data-chapter="([^"]+)"',landing)[1]
            url='../read.html?c='+part
            if label:
                group,tag=label.split(':')
                assert group+':'+slug+'--'+tag in (root.parent/'assembled'/(part+'.tex')).read_text(),label
                url+='#'+label
            number=numbers.get(slug+'--'+label,code)
            title=number+' · '+title
        else:
            url='https://tavisrudd.github.io/math-papers-summary/paper/'+code+'/read/#'+label
        prefix='Background · ' if key in BACKGROUND else ''
        links[key]=f'<a href="{escape(url)}">{escape(prefix+title)}</a>'
    for key,(title,url) in REFERENCES.items():
        links[key]=links.get(key,'')+(' · ' if key in links else '')+f'<a href="{url}">{escape(title)}</a>'
    return links
