"""Text, input choices and references for the independent demonstrations."""

RATES = [(1,"1%"), (5,"5%"), (10,"10%"), (20,"20%")]
EXPERIMENTS = [
    dict(slug="score-selection", code="A57", topic="Prediction",
         title="Calibration after choosing among scores",
         intro="You have several prediction scores and want the one with the smallest cutoff. How much calibration data does that choice cost?",
         featured="40 vs 319", unit="calibration observations",
         takeaway="With 32 scores and 90% coverage, the harmonic guarantee first gives a finite cutoff at 40 observations. Bonferroni needs 319.",
         controls=[("Prespecified scores", [2,4,8,16,32,64],32),
                   ("Calibration points", [31,39,40,63,127,319,511,4095,16383],511),
                   ("Miss budget",RATES,10)],
         left="Rank selection",right="Full sorting", scale="Calibration points", line=1,
         fixture="32 scores · 10% miss budget · one column at a time",
         result="The two timed methods return the same rank, column and cutoff. The statistical comparison above changes the rank. Timing changes only how it is found.",
         method="""For a miss budget δ and m observations, choose the largest descending rank j certified by either of two bounds.
         The first is H<sub>k</sub> j / (m + 1), where H<sub>k</sub> = 1 + 1/2 + … + 1/k.
         The second is (j + √(2j log k) + log k) / (m + 1).
         A conservative upper bound on log k keeps the decision in integer arithmetic.
         Bonferroni uses k in place of H<sub>k</sub>. If no positive rank works, the rule returns an infinite cutoff.""",
         example="Each column contains synthetic magnitudes between 0 and 65,535 in common units. The smallest cutoff wins, with ties going to the earliest column. A larger descending rank can only lower each cutoff.",
         limit="The observations must be independent with a common law. Scores are fixed before calibration. Selection may use the calibration sample, but must be independent of the new observation. The guarantee is marginal. The example measures no out-of-sample coverage.",
         src="calibration.rs"),
    dict(slug="cross-conformal", code="A56",topic="Prediction",
         title="Finite-sample thresholds for CV+",
         intro="How narrow can a cross-validated prediction interval be while retaining its coverage guarantee? Compare two certified ranks on exactly the same folds.",
         featured="Rank 2 vs 0",unit="at 95% coverage",
         takeaway="With 100 observations in five folds, the newer bound certifies a finite interval. The earlier correction gives the whole line.",
         controls=[("Balanced folds",[2,4,5,10,20],5),
                   ("Points per fold",[1,2,5,10,20,50,100,200,500],20),
                   ("Miss budget",RATES+[(40,"40%")],5)],
         left="Endpoint selection",right="Full sorting",scale="Observations", line=1,
         fixture="Five equal folds · 10% miss budget · one intercept fit per fold",
         result="The native comparison times the same CV+ endpoints, including the fold fits. Changing the guarantee moves the endpoints. Changing the order-statistic routine leaves them fixed.",
         method="""Write n = Km for K folds of size m. For m &gt; 1, let μ = (n − 2) / (n − m − 1). For m = 1, take μ = 1.
         The miss bound for positive rank ℓ is (2ℓ − 2 + μ) / (n + μ).
         Barber, Candès, Ramdas and Tibshirani use 2ℓ / (n + 1) plus the smaller of
         2(K − 1) / [K(m + 1)] and (m − 1) / [m(K + 1)].
         Each rule takes the largest admissible rank. At zero the interval is the whole line.""",
         example="A model predicts the mean response outside each fold. For each held-out response, add and subtract its absolute residual from that prediction. The interval uses the ℓth smallest lower endpoint and the ℓth largest upper endpoint. Synthetic responses are integers from 0 to 16,383.",
         limit="The observations must be exchangeable. Form folds independently of their values. Use the same order-invariant training algorithm throughout. These are sufficient marginal guarantees. A weaker bound cannot establish that a narrower interval actually fails.",
         src="calibration.rs"),
    dict(slug="streaming-matching", code="B14", topic="Allocation",
         title="Expected value of a streaming matching",
         intro="An edge can be accepted only when both endpoints choose it. How much matched weight do two ways of sharing random scores retain?",
         featured="+4.41% to −1.16%",unit="change in expected matched weight",
         takeaway="The tournament improves the alternating cycle and loses on a path with heavy outer edges. The advantage depends on the graph.",
         controls=[("Graph",[(0,"Path · 2, 1, 2"),(1,"Path · 1, 1, 1"),(2,"Path · 1, 10, 1"),(3,"Cycle · 3, 1, 3, 1")],3),
                   ("Simulations",[1000,10000,100000,500000],100000)],
         left="Tournament",right="Shared clocks",scale="Graph",line=None,
         fixture="100,000 matchings per graph · identical exponential draws",
         result="The two arms can produce different matchings. Expected weight is the primary comparison. Similar run times need not imply similar outcomes.",
         method="""For an edge of weight w, let x and y be its shares of the total incident weight at each endpoint.
         The tournament accepts it with probability xy(2 − x − y) / (1 − xy).
         Shared exponential clocks give xy / (x + y − xy).
         Both probabilities are one for an isolated edge.
         Multiply each probability by w, then sum over edges. The tournament gains on interior edges with x + y &gt; 1 and loses when x + y &lt; 1.""",
         example="Draw one unit exponential E per edge. At each vertex the tournament takes the largest wE and the clock rule takes the smallest E/w. Only edges chosen at both ends survive. The simulation uses common draws, with the earlier edge winning a numerical tie.",
         limit="These four graphs have degree at most two. The simple maximum rule does not implement the paper’s higher-degree tournament, which requires additional redraws. The comparison is with another streaming rule, not an offline optimum.",
         src="matching.rs"),
    dict(slug="pairwise-sampling", code="A37",topic="Sampling",
         title="Exact sampling with fewer pairwise queries",
         intro="Suppose an oracle compares two candidates. How many calls can you skip and still return the same sample?",
         featured="2,016 vs 3,969",unit="expected calls for 64 candidates",
         takeaway="Skip a duel when both candidates already carry the same label. The final sample is unchanged on every coupled run.",
         controls=[("Candidates",[2,4,8,16,32,64],64),("Trials",[128,512,1024,2048],1024)],
         left="Skip equal labels",right="Query every pair",scale="Candidates",line=0,
         fixture="1,024 trials per size · one candidate has four times the weight",
         result="The oracle in this experiment is a cheap local coin flip. Query counts are a better guide to savings when each comparison requires an expensive external call.",
         method="""Start with one distinct label per candidate. Draw two distinct candidates uniformly, then copy the winner’s label to the loser.
         Stop at consensus. A duel between equal labels cannot change any label.
         With n candidates the mean draw count is (n − 1)². The expected number of paid queries after skipping is n(n − 1)/2, one per unordered pair on average.""",
         example="Candidate zero has weight 4. Every other candidate has weight 1. A duel chooses the winner in proportion to those two weights. The label returned at consensus has the normalized weight law. The simulation uses a separate coin stream for each draw so that both versions see the same winners whenever they query.",
         limit="The probability statement assumes independent uniform pair draws and the specified independent duel law. The trial uses deterministic pseudorandom streams. Skipping changes the number of oracle calls, not how many candidate pairs are drawn.",
         src="duels.rs")
]
