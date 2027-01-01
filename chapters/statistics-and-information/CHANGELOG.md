# Statistics and Information: changes

## v0.232.0

- Tilted Overlaps and Convexity recovers geometric pressures uniformly on the closed simplex for a fixed finite number of uniformly upper-bounded real normalized log weights per word on nonempty common supports at every length over a fixed finite alphabet, given a finite normalized log minimum limit with error O(log(2n)/n) uniform over all real shifts. The worst loss over shifts from optimizing one tilt separately at each shift equals the sup-norm Hausdorff distance from a level set to its closed convex hull. For a fixed positive number of complex square matrix families on a fixed finite nonempty alphabet Σ with a common nonzero word at every length, recovering the limiting hypograph of normalized log counts meeting simultaneous normalized log norm thresholds from only the exact capped minimum pressures at all thresholds and integer orders 1 through K ≥ 1 has minimax sup-norm Hausdorff error log|Σ|/(2K).

## v0.231.0

- Testing Hidden Markov Laws adds nested spectral bounds along multiples of the block length for finitely many finite hidden Markov laws on one finite alphabet with positive initial distributions and a cycle in the product graph. The width for the limiting normalized log overlap is at most the log of the largest cyclic component size divided by block length, uniformly in the exponential weight rates.

## v0.230.0

- Extended Packing Laws of Bounded Hankel Rank to nonnegative hidden presentations with uniformly bounded state count and disjoint block length, including all stationary rank-two laws on a fixed finite alphabet.

## v0.229.0

- Added Testing Exponents at Finite Rank. For finitely many stationary laws of finite real Hankel rank on a common finite alphabet with a shared positive word at every length, the log overlap has a logarithmic remainder uniform in exponential weights.

## v0.228.0

- Testing Hidden Markov Laws gives a chain formula with logarithmic error for weighted log overlap when finitely many finite hidden Markov laws on one finite alphabet have positive initial distributions and a cycle in the product graph. Without a cycle the overlap eventually vanishes. For stationary irreducible finite machines with positive emissions at every state for every letter and permutation updates, six states are necessary and sufficient for a strict gap between overlap and affinity exponents against ordinary reversal.

## v0.227.0

- Added Packing Laws of Bounded Hankel Rank, with a uniform polynomial packing estimate for stationary laws of fixed real Hankel rank and a sharp length exponent at total variation gap 1/2 for compact families admitting finite strictly positive hidden presentations after law-dependent disjoint blocking.

## v0.226.0

- Simulation and Prediction from a Prefix classifies the lower exponential rates of minimax full-record simulation with and without prefix preservation and of worst finite-prior next-letter parameter information given the prefix for laws on a common finite alphabet. For finite stationary families at positive finite preservation rate, it bounds the growth of the number of possible words from below. For finite families of stationary ergodic laws the three rates agree.

## v0.223.0

- Added stability estimates for squared block norms on real unit lines in dimension $r\ge3$ under independent Haar rotations with at least one nonsingleton block per setting.

## v0.222.0

- Added Deletion Costs Under Rare Scan Conditioning. For M independent uniform points on a circle of integer length n → ∞, let S be the minimum open unit arc count and B the fewest deletions leaving nonempty survivors with gaps at most one but no nonnegative uniform quadrature through trigonometric degree n−1 (∞ if impossible) and take a nonnegative integer k below λ = M/n with δ = 1−k/λ, v = Mδ exp(−λ)λᵏ/k!, λ/(log n)² → a ∈ (0,∞), λδ² → ∞, v → ∞ and δv^(1/5) log log n → 0, so that given S above k the scaled cost δ(av/960)^(1/5)(B−S) tends to the unit Weibull law of shape five.
- Added Conditioning on an Exact Scan Minimum. For M independent uniform points on a circle of integer length n tending to infinity, put λ=M/n, L=log n, δ=1−k/λ for integers 0≤k<λ and v=Mδ Pr(Poisson(λ)=k). Assuming λ/L² has a positive finite limit, λδ² and v diverge and δ v^(1/5) log L tends to zero, the chapter gives the sharp total variation change in its pair record for fixed A>0 when conditioning the minimum open unit count to equal k+1 instead of exceeding k.
- Added Deficit Tails and High Moments. For M independent uniform circle points, fixed integer n ≥ 2 and deterministic a in the middle third of [1/(n+1),1/n] in turns, the pth moment root of max(T(a)−D(a),0) tends uniformly in a to the maximum of k exp(−(2k−1)/t) over positive integers k when real p ≥ 1 satisfies p/log M → t ∈ (0,∞), where T(a) minimizes the count in (u,u+a] over u and D(a) is the fewest deletions preventing probability weights on survivors that cancel moments 1 through n−1 and keep moment n of modulus at most −cos((n+1)πa/2)/cos((n−1)πa/2).
- Added The Nearest Arc and the Extremal Satellite. For fixed integer n ≥ 2, margin η ∈ (0,1], cap c ∈ [0,1−η] and a ∈ [1/(n+1),1/n) solving cos((n+1)πa/2)+c cos((n−1)πa/2)=0, among real trigonometric polynomials of degree at most n with supremum norm one, mean −2c times the modulus of Fourier coefficient n and nonpositive set of length a+e turns for prescribed sufficiently small positive e, the length of the symmetric difference with the nearest arc of length a is maximized uniquely up to rotation and reflection by a polynomial with one satellite.
- Added Conditional Sampling at the Cubic Transition. For M independent uniform circle points, deterministic cap c strictly between zero and one, fixed integer k ≥ 1, g = (√(c²+8)+c)/4 and λ = M arccos(g)/(2π) between fixed positive multiples of log M, given that the minimum count on open arcs of length arccos(1/(2g))/π in turns exceeds by at least k the fewest deletions preventing probability weights with first two complex moments zero and third moment of modulus at most c, our exact block redraw averages 1 + o(1) proposals over active samples.
- Added Two Bits of Scan Dependence. For M independent uniform points on a circle of integer length n tending to infinity, with λ=M/n, L=log n, nonnegative integer k below λ, δ=1−k/λ and v=Mδ Pr(Poisson(λ)=k), we prove that a pair of bits, one from the minimum open unit count and one from the pair record defined here for fixed A positive, retains the leading total variation distance of their joint law from the product of its marginals given minimum above k, assuming λ/L² has a positive finite limit, λδ² and v diverge and δ v^(1/5) log L tends to zero.

## v0.221.0

- Added Small Harmonic Moments of Point Clusters. For five centred labelled points in three dimensions with fixed positive probability weights and a locally continuous configuration density positive at zero, the probability that the Frobenius norms of the trace-free second and third moments sum to at most ε is asymptotic to a positive constant times ε^(17/3) as ε tends to zero.
- Added How Many Thresholds Detect Time Direction? For a dense translation of the d-torus with uniform phase, some set of at most d+1 nested thresholds distinguishes the forward and backward word laws of any given measurable real scalar without almost everywhere reflection symmetry, and this bound is sharp even for smooth scalars.
- Added Precision from a Window of Coefficients. For N ≥ 2 positive numbers with elementary symmetric sums cⱼ (c₀ = 1, zero extension), fix integers 1 ≤ m ≤ N−1 and L ≥ 1. If r = cₘ₋₁cₘ₊₁/cₘ² ≤ 1/25, exact coefficients within L of m give the log product of the largest m numbers to absolute error at most log(2) times the (L+1)st power of 25r. For each fixed L the worst-case exponent is sharp already at m = 1, N = L+2.

## v0.220.0

- Added Singular Extremes of Tilted Orthogonal Corners. For a leading p-corner B of Haar O(p+q) with fixed p,q ≥ 1 and determinant weight det(I−B) to power b above −q/2 on positive support, the chapter gives the joint limit of the orthogonal matrix and the inverse (I−B)⁻¹ divided by t when the rth largest singular value of that inverse exceeds t, 1 ≤ r ≤ p, as t tends to infinity.
- Add “Log Weight Ratios and Collisions in Positive Circle Quadrature” on the ordered inverse problem and the collision law for determinant tilts.
- Added Products of Singular Values at Competing Ranks. For the leading p-corner B of Haar O(p+q) with fixed p,q ≥ 1 and weight det(I−B) to fixed power b > −q/2 on positive support, the chapter gives the upper tail equivalent for products of the doubled singular values of (I−B)⁻¹ in decreasing order raised to fixed real powers with at least one positive prefix sum.
- Added Singular Values Through a Cluster. For fixed integers N ≥ h ≥ 2, the estimates for all h−1 small singular values and both singular directions are uniform over spacing ratios when a Cʰ curve in ℝᴺ is sampled at h distinct real parameters tending to zero and the remaining columns approach limits that form a basis with the first h Taylor coefficients.
- Added Exact Readings of Large Singular Gaps. For the leading p-corner B of Haar O(p+q) with fixed p,q ≥ 1 weighted by det(I−B) to fixed power b above −q/2 on positive support, we prove that given simultaneous exceedances of any nonempty set of adjacent log gaps of the decreasing singular values of 2(I−B)⁻¹ with 1 appended, the excesses converge in total variation to independent exponentials as all selected thresholds diverge.

## v0.218.0

- Added The Degree Cost of a Circular Scan. For M independent uniform circle points and integer n ≥ 3, the probability of destroying nonnegative quadrature for uniform probability through trigonometric degree n−1 with fewer deletions than the minimum open 1/n-turn arc count lies between c n/M and C n/M for sufficiently large M ≥ K n² log M, with the lower bound valid already for sufficiently large M ≥ K n log M and all constants absolute.
- Added The Leading Constant for a Dense Circular Scan at Fixed Degree. For M independent uniform circle points and fixed integer n ≥ 3, the probability of destroying nonnegative quadrature for uniform probability through trigonometric degree n−1 with fewer deletions than the minimum open 1/n-turn arc count is 2π cot(π/n)/M with error of order at most M^(−3/2) as M grows, with constant depending on n.
- Added The Transition Between Two Scan Profiles. For sums of products of independent mean-one exponentials with weights x sin x divided by sin(jx) sin((j+1)x) for x = π/n and j = 1,…,n−2, or two copies of 1/(r(r+1)) for each integer r ≥ 1, the expected excesses above any nonnegative threshold differ by at most order 1/n² as the integer n tends to infinity, and this order is sharp at zero.
- Added Relative Tails of Sampled Scan Clearances at Fixed Degree. For M independent uniform circle points and fixed integer n ≥ 3, we prove Pr(E(t+h√(βt)) given E(t)) → exp(−h) for β = (π/n)/sin(2π/n), fixed h ≥ 0 and ε ∈ (0,1/2) as M,t → ∞ with √(t/β) ≤ (1/2−ε) log M, where E(t) requires both that fewer deletions than the minimum open 1/n-turn arc count suffice to prevent exact nonnegative quadrature for uniform probability through trigonometric degree n−1 and that some ordered sample pair starting at that minimum has forward distance 1/n−d with positive d ≤ K(log M)²/M² and (M−2)²d/n ≥ t for sufficiently large fixed K depending on n.
- Added A Transition in Sampled Clearances as Degree Grows. For M independent uniform circle points and integers 3 ≤ n ≤ M^(1/5), as M, n, t → ∞ with n = o(√log M) and t/n⁴ → s positive and finite, we prove (M/n)Pr(E(t))/F(t) → exp((2π²/3)√(2s)), where E(t) requires both that fewer deletions than the minimum open 1/n-turn arc count suffice to prevent exact nonnegative quadrature for uniform probability through trigonometric degree n−1 and that some ordered sample pair starting at a full minimum has forward distance 1/n−d with positive d ≤ Kn(log M)²/M² and (M−2)²d/n ≥ t for sufficiently large fixed absolute K, and F(t) is the expected positive part after subtracting t from the sum of two infinite rows of independent products of two independent mean-one exponentials, each row weighted by 1/(r(r+1)) for r ≥ 1.

## v0.217.0

- A Sharp Deletion Threshold for Circle Quadrature with a Capped Harmonic. For M independent uniform circle points, let D be the fewest deletions preventing probability weights on the survivors with first moment zero and second moment of modulus at most c. In this degree-two case, for each fixed positive integer k, the minimum count on open arcs of angular length 2 arccos((1−c)/2) exceeds D by at least k with probability of order ((1−c)/M)^(2k−1) uniformly for 0 ≤ c < 1. At c = 1 the counts agree almost surely.
- Add “When the Gap Test Fails for Random Circle Quadrature” on the growing erasure window and the first misleading deletion.
- Added Choosing a Harmonic Cap After Sampling. For M independent uniform circle points and fixed integer n ≥ 2, the supremum of T(a)−D(a) over widths a ∈ [1/(n+1),1/n] in turns equals one with probability 1−Oₙ(1/M), where T(a) minimizes the count in (t,t+a] over t and D(a) is the fewest deletions precluding probability weights on survivors that cancel moments 1 through n−1 and keep moment n of modulus at most −cos((n+1)πa/2)/cos((n−1)πa/2).
- Added The Cubic Deletion Transition. For M independent uniform circle points, fixed integer k ≥ 1 and deterministic third moment cap 0 ≤ c ≤ 1, put g = (√(c²+8)+c)/4 and λ = M arccos(g)/(2π). For λ between fixed positive multiples of log M, we give a two-term equivalent for the probability that the minimum count on open arcs of length arccos(1/(2g))/π in turns exceeds by at least k the fewest deletions preventing probability weights with first two complex moments zero and third moment of modulus at most c.
- Added When Scan and Deletion Thresholds Separate. Given M independent uniform points on a circle of integer length n → ∞, nonnegative integer h below λ = M/n and δ = 1−h/λ with λ/log² n tending to a finite positive constant, λδ² → ∞ and Mδ exp(−λ)λʰ/h! bounded above and away from zero, the minimum deletion cost (infinite if impossible) leaving nonempty survivors with gaps at most one but no nonnegative quadrature for uniform probability through trigonometric degree n−1 exceeds the least open unit arc count with high probability.
- Added When a Fixed Deletion Budget Defeats the Gap Test. For M independent uniform points on a circle of integer length n, with n,M → ∞, fixed integer h ≥ 0 and λ = M/n = log M + h log log M + x for bounded x, the probability that some deletion of at most h samples leaves all gaps at most one but no nonnegative quadrature for uniform probability through trigonometric degree n−1 in turns is asymptotic to 2 exp(−x)/(h! λ) times a factor equal to exp(−exp(−x)) for h = 0 and one otherwise.

## v0.216.0

- Added Time Reversal Under Noisy Observation. For a dense rotation of a compact metrizable abelian group with uniform phase, a finite Borel partition with null cell boundaries and conditionally independent observations from fixed label laws, the optimal equal-prior error exponent for detecting time reversal equals the minimum over reflections of the mean negative log affinity at order one half.
- Added Prescribing the Error of a Time Reversal Test. For any probability-preserving standard Borel automorphism with almost all orbits infinite and any positive nonincreasing convex profile tending to zero with bounded dyadic ratio, one ternary Borel coding makes the optimal equal-prior reversal error asymptotic to that profile for every fixed nonconstant memoryless channel.
- Added Which Time Reversal Profiles Are Possible? For positive eventually nonincreasing null r with bounded dyadic ratio, some stationary finite-alphabet input through one fixed strictly positive finite memoryless channel has optimal equal-prior reversal error asymptotic to r(n) and relative entropy against reversal log(1/r(n)) + o(1) exactly when shifting n back by ⌊log(1/r(n))⌋ preserves r asymptotically.
- Added Detecting Reversal Beyond Polynomial Rates. For every fixed β greater than one and any probability-preserving standard Borel automorphism with almost all orbits infinite, one ternary Borel coding gives optimal equal-prior reversal error asymptotic to exp(−(log n)^β) for every fixed nonconstant memoryless channel.
- Added The Square-Root Threshold for Reversal Tests. For positive a, some stationary finite-alphabet input through one fixed strictly positive finite memoryless channel has optimal equal-prior reversal error asymptotic to exp(−nᵃ) and relative entropy against reversal at most nᵃ + o(1) exactly when a is less than one half.
- Added A Local Lag Test for Reversal Errors. For eventually convex errors r with λ(n) = −log r(n) eventually nondecreasing and eventually at least (log n)², some stationary finite-alphabet input through one fixed strictly positive finite memoryless channel gives optimal equal-prior reversal error asymptotic to r(n) and relative entropy against reversal at most λ(n) + o(1) exactly when n − ⌊λ(n)⌋ is eventually positive and λ(n) − λ(n − ⌊λ(n)⌋) tends to zero.
- Added Endpoint Tests for Time Reversal. For positive eventually nonincreasing, eventually discretely convex targets r with r(n) = O(n⁻ᵅ) for some positive α and λ(n) = −log r(n), some stationary finite-alphabet input through one fixed strictly positive finite memoryless channel gives optimal equal-prior reversal error asymptotic to r(n) and relative entropy against reversal at most λ(n) + o(1) exactly when n − ⌊λ(n)⌋ is eventually positive and λ(n) − λ(n − ⌊λ(n)⌋) tends to zero.

## v0.180.0

A89. Critical-Line Bounded-Variance SGD, Capped-HH Resistance, and Unequal-Weight 3-Way Acceleration: derives exact variance weights and the sharp Holder tail-peeling criterion H_{1-1/beta}(W, pi) < 1 for noisy unequal-weight 3-way randomized composition, yielding log-free Pell-Lucas (1.28222) and Narayana (1.28348) low-noise SGD rates strictly beating equal-weight 3-way composition across all alpha > 1/2; resolves the critical SGD noise line sigma^2 = c_0 N^(-1) L^2 D^2 (alpha = 1/2) by proving 0 < c_crit <= 1/4 and a polynomially vanishing dimension-free randomized-to-deterministic error ratio O(c_0^Delta_Nar) -> 0 as c_0 -> 0+; and certifies exact L1 pathwise (d >= N+2) and L3 two-point (d >= N+1) resistance across the entire 1-capped Huber-to-Huber band for all N >= 2 alongside exact Q(sqrt(3)) sum-of-squares L1/L3 resistance on the N = 2 plateau down to (137/10000) L^2 D^2.

## v0.176.0

- A87 adds the strongly convex mixed minimax results.
- A88 extends the two-step transition to dimension three, widens the range where randomization helps and gives an asymptotic bound without the logarithmic factor.

## v0.173.0

A87. Exact Randomized Minimax Stepsize Laws for Smooth Convex Optimization: for smooth convex functions on R^d (d >= 1), proves exact dimension-free one-step randomized minimax stepsize laws and matching one-dimensional Huber Yao duals across all mixed initial potentials theta*(f(x_0)-f(x*)) + (1-theta)*(L/2)*||x_0-x*||^2, certifying minimax optimality of the Grimmer-Shu-Wang exponential law at theta = 1 and beating deterministic Lemniscate by 12.65 percent at theta = 0; proves one-step randomization resistance at 1/4 for objective gap; extends the one-step suboptimality-to-gradient minimax law to all strongly convex smooth classes with a uniform continuous density at condition number 2; and certifies by an exact rational 5-by-5 LDL^T factorization that a single fair coin flip of two-step pure gradient descent achieves 71/1250 = 0.0568, strictly beating deterministic two-step Lemniscate (1/Omega_2^2 approx 0.057708).

A88. Randomization Phase Transition for Bounded-Variance SGD and PEP Resistance Hierarchy: proves pathwise resistance to randomization, adaptivity, and clairvoyant schedules on the single fixed Grimmer-Shen Huber-Rademacher instance in dimension d >= N + 1 throughout the uncapped Huber-to-Huber regime; establishes the sharp universal 1/(c^2 N) Riccati boundary law with uncapped Huber-to-Huber asymptotic 1/(4N); proves complete Jensen resistance at N = 1; certifies the N = 2 plateau at (sqrt(3), 3/2) by a rank-1 sum-of-squares dual and a two-phase N = 2 randomization transition by an exact rational 9x9 LDL^T dual and self-contained four-function lower bound; establishes an exact exponent-level phase transition at alpha_c = 1/2 under sigma^2 = c_0 N^(-2 alpha) L^2 D^2 where randomization beats all deterministic predetermined nonnegative schedules by a polynomial factor in N for every alpha > 1/2; and proves strict separations among the four PEP randomization-resistance levels L1-L4 together with a quantitative cross-realization dual-mass lower bound.

## v0.168.0

A85. Chow-Rashevskii Collapse of Nonlinear Partial Views and Step-2 Carnot HGR Spectra: for smooth partial-view submersions on a connected d-manifold with vertical fibre distributions, proves pointwise, C^1, and L^2(mu) Chow-Rashevskii collapse of shared representations under smooth strictly positive densities, a compact Doeblin spectral gap versus non-compact Cauchy essential-spectrum dichotomy for alternating conditional expectations T = E_1 E_2 E_1 (characterizing vanishing unit-variance contrastive alignment loss), and exact Mehler-Hermite singular values, a mode-switching phase transition, Theta(eps^(-1)) effective-dimension scaling, and a Diophantine trichotomy for correlated Gaussian Heisenberg-circle and multi-dimensional step-2 Carnot submersions.

A86. Sibuya--CKA Gallery-Size Law, Dimension Reversal, and Heavy-Tail Escape: determines the exact gallery-size asymptotics of mutual k-nearest-neighbor alignment for fixed k >= 1 via a leave-one-out survival-copula identity; proves the exact bivariate normal law with Gamma-moment prefactor C_k(r) in (pi/4, 1), lifts it to centered jointly Gaussian representations with population linear CKA r in (0, 1) under fourth-moment effective rank r_{4,min} >> (log n)^2 and second-order stable rank s_min >> log n (and r_2, sr_1 >> (log n)^3 for cosine similarity), gives a spiked counterexample showing r_2 >> log n is insufficient, and proves the exact critical amplification exp(2r(1-r)^2/(c(1+r)^4)) at d = floor(c(log n)^2); proves fixed-dimension reversal to (1 + chi^2)(k/n) for cosine and Euclidean mutual k-NN alongside inner-product non-reversal; and proves a positive asymptotic floor mu_k = k^{-1} E[R_tail(alpha_k, beta_k)] under positive upper tail dependence with an L^2-normalization dichotomy for elliptical Student-t and coordinate-wise regularly varying embeddings (with smooth cosine decay Theta(k/n) for alpha > 2d - 2).

## v0.166.0

A83. Procrustes Holonomy, Orientability Thresholds, and Bures-Wasserstein Curvature: for cycles of m >= 3 full-rank n-by-d representations with nondegenerate pairwise cross-Grams, proves sharp Z/2-holonomy thresholds for whitened (d >= 1, n >= d+1) and unwhitened cycles with Moebius rigidity and a global SO(d)-orientability criterion for graphs, exact triangle and Moebius cycle-GPA excess bounds, a Grassmannian hidden-dimension rank certificate (sharp at m = 3) and codimension-1 spectral dichotomy (d >= 2) for noiseless linear views, and exact second-order discrete Bures-Wasserstein triangle holonomy (d >= 2), a non-asymptotic Sylvester-Lyapunov bound, power-law spectral-tail blowup scaling, and a linearized coboundary synchronization bound on simplicial 2-complexes with H^1 = 0.

A84. Conformal Rigidity of Neighbor and Spanning-Tree Alignment: proves the asymptotic anisotropy law and conformal rigidity of mutual k-NN overlap for locally Riemannian distances on compact smooth m-manifolds (m >= 2), conformal rigidity of minimum spanning tree edge overlap and H_0 death-time rank-correlation collapse for geodesic and zero-measure-sphere chordal distances (under non-constant warps without positive-measure level sets), and Liouville-Moebius rigidity with the exact stereographic L^2 phase transition of centered linear CKA on (S^m, Unif(S^m)).

## v0.160.0

A82. Exact Sampling from Uniform Pairs determines, for n ≥ 3 and every bound on weight ratios, the minimax orders of the mean observation count and its quantiles of levels in [3/4,1) among samplers that turn independent uniform pairs with proportional winners into one exact proportional draw for every positive weight vector.

## v0.158.0

A79 credits the fixed-size coupon collection argument for averaging pair omission probabilities and
explains how the number of labels hit can vary in the score model.

A81. Choosing Among Four Prediction Scores After Calibration. For m ≥ 3 independent calibration points and an independent test point of the same law, we give the exact worst miss probability at level 1/(m+1) over all laws, all quadruples of atomless scores fixed before sampling and all choices among them based on calibration data alone.

## v0.157.0

A80. Added a three-function correlation bound for bounded nonnegative increasing Borel tests of (X, Z), (Y, Z) and (X, Y, Z) with independent real inputs X, Y and Z.

## v0.155.0

A78. For fixed positive integer quotas on at least two sets of positive finite Poisson intensity, we characterize the nonnegative weights that give a universal lower bound by adding pair overlap corrections to the product of success probabilities.

A79. The Harmonic Deficit After Choosing a Prediction Score. For k ≥ 3 atomless prediction scores fixed before m independent calibration points of a common law, we give the leading deficit from the harmonic bound on the worst miss factor for selection from calibration data alone at level 1/(m+1) as m/(k log k) tends to infinity.

## v0.154.0

A16 specifies the prior bounds and threshold cases, corrects the truncation step for cluster counts and
restricts the Calogero calculation to points off the collision planes.

A41 clarifies the noise, reference measure, rank and small-loss assumptions and updates the credits for
feedback, Gaussian characterisations and Poisson estimation.

A57 distinguishes shared calibration data from the independent samples used for comparison. The circle
example approaches the harmonic bound as the sample grows for a fixed number of scores.

## v0.153.1

A62 separates the information carried by each message before averaging, states the independence assumptions and explains the Lovász extension used in the proof.

## v0.153.0

A4 restricts the parameter in the critical case to the open interval from zero to one.

A26 specifies the swap rate, the character and plaquette hypotheses and the precision of numerical bounds.

A60 identifies the prediction event for a fixed rank and credits the account of the Brownian stopping rule.

A75 distinguishes the functions annihilated by the three operators and the domains of the spectral and probabilistic formulas.

## v0.151.0

A25 updates its reference to the revised title of A59.

A32 corrects the fixed-order predictive mean. The quadratic cost is an upper bound in general and an equality for mutually absolutely continuous laws at every site. Disjoint point masses can give linear cost. The chapter distinguishes earlier walk and sequential-testing results from its pilot bounds.

A37 states the support and independence conditions in the predictive comparison for merging blocks and updates the title of A32.

A38 specifies the alternatives on which exactness is required for each lower bound, uses integer blocks for meeting times and clarifies which results come through secondary accounts.

A42 specifies when the true mean is attained in the singular model and updates its reference to A68.

A50 explains how Mitter and Newton’s formula gives the nondegenerate Gaussian criterion, states the rank restriction for the infinite rate and specifies the coordinates used to measure the drift.

A52 specifies which probabilities are conditional, where independence is required and when the supremum is attained. It gives the scope of the comparison with earlier coupling results.

A55 updates its references to the revised title of A59.

A56 states the joint independence required for random divisions, corrects the summary of the lower endpoint rank and whole-line case in pooled CV+, and specifies the sampling and level restrictions in the comparison with Yi.

A57 states the harmonic bound relative to the nominal level, clarifies its uniformity in sample size and distinguishes the excursion probability of Robbins and Siegmund from a maximum over a sampling window.

A59 clarifies that the strict size bound applies at positive levels, specifies joint sign invariance and repeats the nonzero condition in the angle test. The title and source attributions reflect these distinctions.

A68 states the balance assumption for odd powers, distinguishes fixed-sample prediction from the stopping problem and gives the analytic hypotheses for the limit law.

A69 explains how cut weights select which three-site marginals contribute to the dependence cost and gives the source for the width normalization.

A73 explains how secret sharing realizes the required cuts simultaneously, states the range of the line formula and makes clear when a prime power suffices.

## v0.146.1

A42 compares the information gained from one observation with the cumulative redundancy studied by Clarke and Barron. It distinguishes the numerical comparison at a fixed horizon from its extrapolation and clarifies how the information gain decays.

## v0.109.2

Changed:

- How Many Extra Patients Explain the Data?: credits added to Masten and Poirier and to Machado, Shaikh and Vytlacil for measures of a violation.

- When Can Two Adaptive Surveys Be Merged?: credit added to Kellerer for the existence of a signed law.

- How Much One Exact Cooling Run Reveals About a Singularity: Log-Cubed Precision and a Ratio of Beta Functions: the paper of Davis, Mulrow and Resnick is described from its review.

- When Signs of Direct Effects Guarantee Faithfulness: the paper of Wermuth and Cox is described from its text: two examples and two conditions that exclude a cancellation.

- What Experiments Tell about Individuals: credit added to Kellerer for the existence of a signed law.

No released statement or number has changed.

## v0.107.0

Extended:

- For Every m ≥ 2 Some Trace-Symmetric Quantum Device Has Finite Inflation in Fewer than m Copies and Infinite Inflation in m Copies. New Section 7, with Theorems 7.1 and 7.5, Corollary 7.2 and Lemmas 7.3 and 7.4: in dimension three, the devices with finite inflation whose two copies have infinite inflation are exactly those with one explicit Kraus span of dimension five, up to congruence; which products of two different devices behave in this way if neither Kraus span contains a positive definite matrix; and common zeros of full Schmidt rank d, which occur for every d ≥ 4 and for no d ≤ 3. The former Section 7, on limits, is Section 8.

No released statement or theorem number has changed.

## v0.106.0

One new chapter:

- Partner Extensions, Arimoto–Rényi Less-Noisy Orders, and Marginals Modulo Prime Powers: when comparing two channels beside every independent partner is the same as comparing them at every prior, which values detect sufficiency through a zero gain, and an order of channels by Rényi entropy with auxiliary variables, with the binary erasure channel as its largest element at order two.

No released statement or number has changed.

## v0.104.0

One new chapter:

- For Every m ≥ 2 Some Trace-Symmetric Quantum Device Has Finite Inflation in Fewer than m Copies and Infinite Inflation in m Copies.

No released statement or number has changed.

## v0.102.0

Two new chapters:

- Differential Operator Orders for Entropy Production in Structured Linear Diffusions: exact minimal orders of the linear differential operators for the scaled cumulant generating function of entropy production, and the Galois groups behind them, for low-rank skew, normal, circulant, block-triangular, Jordan, skew-Hamiltonian, graph-supported and Kronecker drifts.

- Singularity Taxonomy of Differential Operators and Fluctuation Phase Transitions for Linear Diffusions: which singular points of these operators are felt by the generating function, the exponents 1/(2q) at the edge of its domain for general quadratic observables, and when quadratic boundary terms make it diverge before that edge.

No released statement or number has changed.

## v0.95.0

Extended:

- A Trace-Symmetric Quantum Experiment on Matrices Never Raises the Inflation of Another Exactly When It Is Two Draws from One Random State: valid devices that measure and prepare and still do harm are now given from dimension 3 on, where the released text had them from 5 on, with credit to Tóth and Gühne for an entangled counterexample of size 3 x 3 to the same earlier theorem; new Section 6 gives the supremum of the factors by which a device multiplies the finite inflations of others as the reciprocal of the value of a conic programme, with the exact supremum e-1 for a family in dimension e at least 3 and the exact value for every valid qubit device, and shows that valid devices with a range of dimension at most two are harmless.

- The Worst Failure of Joint Tests Is a Shannon Capacity: added to Section 8, a finite certificate for the statement that one reversible experiment is at most as dangerous as another beside every reversible partner, whose least value is the supremum of the quotient of their inflations; a partner with one outcome more than the first experiment shows any failure, which also improves the number of outcomes in two earlier theorems; and up to three outcomes the two inflations alone decide.

No released statement or number has changed.

## v0.94.0

Two new chapters:

- For Given Pair Laws, Mutual Information Summed over Cuts Is Convex up to Five Sites, but Not Always Beyond.
- No Finite Level of the Sum-of-Squares Hierarchy Makes a Partner Test Safer.

In the chapter on the cheapest dependence between sites: a credit to Buzzi and Zambotti for the functional, the claim of novelty narrowed accordingly, and a pointer to the new chapter on convexity.

No released statement or number has changed.

## v0.92.0

Extended:

- How Much One Exact Cooling Run Reveals About a Singularity: Log-Cubed Precision and a Ratio of Beta Functions. New Section 5 on the price of approximate samples: the error that no length of the run removes, on both sides, with and without heights. New Section 6 on the cost in draws from the starting law: one path needs exponentially many, while independent samples at one low temperature reach the best power of the precision for volumes with a remainder of power type; and how many exact samples are needed, and how cold, if all temperatures are available. Theorem 3.4(c) now has the second term of the mean number of changes, with Theorem 3.7. The old Sections 5, 6 and 7 are now 7, 8 and 9.

Extended:

- One Random Experiment Gives Exact Samples at Every Temperature, and Its Changes on Cooling Measure the Singularity. The lower bound for the expected number of coin tosses, Theorem 9.1(c), now holds at every real analytic loss with values in [0,1] and minimum 0, also at the loss 0 and at losses with maximum 1, on manifolds of dimension at least 1. Corollary 9.2 no longer asks for a maximum below 1.

Three released statements have changed: Theorem 3.4(c) of the chapter on one cooling run is sharper, and Theorem 9.1(c) and Corollary 9.2 of the chapter on exact samples are more general. In the chapter on one cooling run the old Sections 5, 6 and 7 are now 7, 8 and 9.

## v0.91.0

Two new chapters:

- Functions on a Finite Table with Impossible Cells Split into Interactions Exactly When the Complex of Its Possible Cells Is Cohen-Macaulay.
- Asymmetric Covariances Force Irreversibility in Stationary Gaussian Records with Bounded Spectral Density.

No released statement or number has changed.

## v0.90.0

Extended:

- Entropy Production of Linear Diffusions and Half-Spin Representations. New Section 8 lifting quadratic observables with nonzero symmetric V of rank ℓ ≥ 1 to an affine element of so(n, n + ℓ) (with ambient signature independent of the inertia of V) and producing affine-in-κ spinor matrices of size 2^(n + ⌊(ℓ − 1)/2⌋) (real for ℓ ≡ 0, 1, 7 mod 8), with explicit 2^n × 2^n fermion formulas on Λ(ℝ^n) (ℓ = 1, real) and Λ(ℝ^n) ⊗ ℂ (ℓ = 2, complex) attaining the sharp Galois lower bound when G = 0 and A is generic stable. The conclusion is now Section 9; no released theorem changes its number or wording.

No released statement has changed. No released number has moved, except that the section on limits of the extended chapter is now Section 9.

## v0.87.0

Extended:

- The Worst Failure of Joint Tests Is a Shannon Capacity. New Section 8 on how many outcomes a failure needs: a reversible experiment with at most three outcomes multiplies its inflation exactly with that of every other experiment on a finite set; with four outcomes this fails for two copies of an explicit reversible experiment, though no valid reversible experiment makes one with four outcomes worse; and the largest factor by which a reversible experiment can multiply the finite inflation of a partner is the reciprocal of the value of a completely positive programme, on regular graphs a multiple of the fractional packing number. No earlier statement changes.

A remark on two copies of one qubit device added in:

- A Trace-Symmetric Quantum Experiment on Matrices Never Raises the Inflation of Another Exactly When It Is Two Draws from One Random State.

Pointers to the new results added in:

- The Price of a Nat: Tracking a Stationary Signal without Back-Action or Joint Motion.
- Extra and Negative Patients: Equally Many in Trials with at Most One Arm More than Treatments.

No released statement has changed. No released number has moved, except the conclusion of The Worst Failure of Joint Tests Is a Shannon Capacity, now Section 9.

## v0.86.0

Extended:

- Choosing the Best of k Prediction Scores on Independent Calibration Data Costs at Most a Harmonic Number. New Section 6: the user may also choose the sample size, at the strictest level and for scores without atoms. It gives, in the limits stated there, the largest mean of the size times the miss and, for stopping times, the largest ratio of the mean miss to the mean of one over the size. No released statement or number has changed, except that the section on limits is now Section 7.
- "One Random Experiment Gives Exact Samples at Every Temperature, and Its Changes on Cooling Measure the Singularity" has a new Section 9. If the loss has values in [0,1] and is seen only through tosses of coins, rejection that stops at the first head has the least expected number of tosses among samplers that are exact at every measurable loss with values in [0,1], for a reference measure without atoms; the same bound holds among samplers exact at every real analytic loss with values in [0,1] and minimum 0, on a compact connected real analytic manifold without boundary with a smooth positive density, at each such loss that is not constant and has maximum less than 1. No earlier statement changes and no number of a statement moves; "Limits" is now Section 10.

Pointers to the new results added in:

- An Exact Early Claim Fixed in Advance Cannot Improve: The First-Order Price of Stopping Times for Independent Data.

No released statement has changed. No released number has moved, except those of the sections on limits named above.

## v0.85.0

Two new chapters:

- What a Curious Agent Spends at a Singular Truth Has a Limit Law, and for Odd Powers Its Infimum Is the Learning Coefficient.
- Largest Entropy Is the Cheapest Dependence Between Three Sites, but Not Always Between Four.

Extended:

- When Signs of Direct Effects Guarantee Faithfulness. A new section on experiments: if variables of a linear Gaussian model are set at random, no independence can be hidden exactly when the skeleton of the remaining arrows is a forest; with the arrows reversed these sets are the loop cutsets of Bayesian networks. By known results on sets that meet all cycles, a cheapest set is found in polynomial time if variables with effects have at most two direct causes and the others at most three, and finding it is NP-hard beyond either limit. No released statement or number has changed, except that the section on limits is now section 10.
- A Stationary Wonham Filter Is Reversible Only If Its Signal Is Independent Ladders in Orthogonal Channels. In discrete time, if all transitions are possible, a belief with finite entropy production takes at most as many values as there are letters, not only at most the square of this number, and this is attained. New: for a primitive world and readings that change the odds by a bounded factor the entropy production per step is 0 or infinite; for Gaussian readings of two states, with all transitions possible, it is finite; an observer who chooses the question can, in suitable worlds, be in equilibrium with any number of beliefs. No number has changed.

Pointers to these results added in:

- Never Certain: Finite Deterministic Machines as Exact Bayesian Filters with Positive Beliefs.
- The Curious Gambler: As Preferences Weaken, a Worse Arm Costs Half a Nat per Unknown Parameter.

One released statement has changed, in A Stationary Wonham Filter Is Reversible Only If Its Signal Is Independent Ladders in Orthogonal Channels: the bound on the number of values of a belief is sharper, as said above. No released number has moved, except that the section on limits of the chapter on signs is now Section 10.

## v0.84.0

Two new chapters:

- A Trace-Symmetric Quantum Experiment on Matrices Never Raises the Inflation of Another Exactly When It Is Two Draws from One Random State.
- Extra and Negative Patients: Equally Many in Trials with at Most One Arm More than Treatments.

Extended:

- The Price of a Nat: Tracking a Stationary Signal without Back-Action or Joint Motion. New Section 6: how much heat a sensor saves if it may push a reversible Gaussian signal without changing the law of its present value. No earlier statement changes.

Pointers to the new chapters added in:

- How Many Extra Patients Explain the Data?, with credits for the two robustness numbers of quantum resources and a more exact sentence in the conclusion.
- Two Draws Detect Positivity.
- The Worst Failure of Joint Tests Is a Shannon Capacity.

No released theorem or number has changed. One example in The Price of a Nat has a new last sentence, which points to the new section.

## v0.83.0

One new chapter:

- Without Randomisation, the Supremum of the Coverage Error of a Symmetric Rule over All Populations with a Density Is at Least the Distance from the Level to the Multiples of 1/(m+1).

No released statement or number has changed.

## v0.82.0

Extended:

- Cross-Conformal Prediction and CV+ with a Symmetric Training Algorithm Miss with Probability Below Twice the Level. A converse of the design bound: a set of stars that gives the nominal value is a block design with multiplicities, and the smallest such sets are Steiner designs.

No released statement or number has changed.

## v0.79.0

Cross-references to related chapters and short remarks added in:

- Choosing the Best of k Prediction Scores on Independent Calibration Data Costs at Most a Harmonic Number.
- How Much One Exact Cooling Run Reveals About a Singularity: Log-Cubed Precision and a Ratio of Beta Functions.
- Cross-Conformal Prediction and CV+ with a Symmetric Training Algorithm Miss with Probability Below Twice the Level.
- Only Groups of Permutations Are Valid for All Sums at All Levels, and Swaps Are Wrong by Less than a Factor Two.
- Exact Randomisation Tests with Balanced Re-Draws and the Existence of Designs.
- The Worst Failure of Joint Tests Is a Shannon Capacity.
- Two Draws Detect Positivity.
- An Exact Early Claim Fixed in Advance Cannot Improve: The First-Order Price of Stopping Times for Independent Data.

No released statement or number has changed.

## v0.78.0

One new chapter:

- How Much One Exact Cooling Run Reveals About a Singularity: Log-Cubed Precision and a Ratio of Beta Functions.

Credits to earlier work on convex hulls and extremes, and a pointer to the new chapter, added in the chapter on exact samples at every temperature.

No released statement or number has changed.

## v0.77.0



## v0.77.0



## v0.77.0

Three new chapters:

- Leaving Out Re-Draws Near the Data: In Large Samples a Small Error at Usual Levels, a Large One at Strict Levels.
- Boundary Terms Never Matter Between Two Stationary Gaussian Processes: Finite Moments inside the Spectral Interval.
- Pooling Several Independent Records: Each Heavy One Costs a Factor, Each Fine One Is Free.

Sharper numbers and pointers in the chapter on fixed lists of permutations, whose bounds for balanced relabellings at the level 5 percent fall from 14.8 to 13.48 percent and from 6.4 to 5.82 percent; pointers to the new chapters in the chapters on entropy production and on the price of pooling.

No released statement or number has changed.

## v0.76.0

Three new chapters:

- Empty Prediction Sets in Every Group: A Uniform Turán Density When Groups May Depend on the Response.
- Only Groups of Permutations Are Valid for All Sums at All Levels, and Swaps Are Wrong by Less than a Factor Two.
- An Exact Early Claim Fixed in Advance Cannot Improve: The First-Order Price of Stopping Times for Independent Data.

Extended:

- Which Fixed Lists of Permutations Are Valid for Every Statistic? Only Groups, and One Level Decides New Propositions 2.8 (rotations) and 5.7 (the difference of means with balanced relabellings), and pointers to the new chapter on sums.

A reference to the new chapter on groups added in:

- How Often Can a Prediction Set Be Empty? Conformal Prediction and Turán's Problem.

Credits to earlier work brought up to date in:

- Cross-Conformal Prediction and CV+ with a Symmetric Training Algorithm Miss with Probability Below Twice the Level.
- The Price of Pooling Two Exact Observers Depends Only on the Likeliest Values.
- When Can Two Adaptive Surveys Be Merged?
- When Signs of Direct Effects Guarantee Faithfulness.
- Which Fixed Lists of Permutations Are Valid for Every Statistic? Only Groups, and One Level Decides.

No released statement or number has changed.

## v0.75.0

One new chapter:

- Choosing the Best of k Prediction Scores on Independent Calibration Data Costs at Most a Harmonic Number.

## v0.74.0

Extended:

- The Price of Pooling Two Exact Observers Depends Only on the Likeliest Values. New Sections 7 and 8: when the price of pooling is attained, with the cases of a uniform question and of a fair coin, and the largest loss for given numbers of values; what changes if the partner is only nearly exact, with the exact constant of the square-root term and the condition under which it vanishes. The conclusion is now Section 9. No released statement or number of a statement has changed.

## v0.74.0

Extended:

- How Bad Can a Calibration Sample Be? A Ceiling in Convex Order for Full Conformal Prediction. New Section 5.1 with Theorems 5.3, 5.5 and 5.6, Lemma 5.4 and Corollary 5.7: for two calibration points and level 1/3, the places where one rule can reach the bound, and a law below the law of a miss probability in convex order that is not the law of a miss probability. No released statement or number has changed.

## v0.73.0

Extended:

- Cross-Conformal Prediction and CV+ with a Symmetric Training Algorithm Miss with Probability Below Twice the Level. New Section 7: p-values without smoothing may be averaged over several divisions into folds, or over several algorithms, chosen without looking at the data, and the miss probability stays below twice the level; what averaging does not do.
- How Often Can a Prediction Set Be Empty? Conformal Prediction and Turán's Problem. New Theorem 3.6 and Corollary 3.7: one eigenvalue bound for rules that mark points in blocks, and data that extend to finitely many exchangeable points.

A reference to another chapter added in:

- Which Fixed Lists of Permutations Are Valid for Every Statistic? Only Groups, and One Level Decides.

No released statement or number has changed.

## v0.72.0

Credits to earlier chapters of this volume, and references to other chapters, added in:

- Cross-Conformal Prediction and CV+ with a Symmetric Training Algorithm Miss with Probability Below Twice the Level.
- How Bad Can a Calibration Sample Be? A Ceiling in Convex Order for Full Conformal Prediction.
- How Often Can a Prediction Set Be Empty? Conformal Prediction and Turán's Problem.
- The Price of a Nat: Tracking a Stationary Signal without Back-Action or Joint Motion.

No released statement or number has changed.

## v0.71.0

One new chapter.

- Cross-Conformal Prediction and CV+ with a Symmetric Training Algorithm Miss with Probability Below Twice the Level.

## v0.70.0

Three new chapters.

- How Bad Can a Calibration Sample Be? A Ceiling in Convex Order for Full Conformal Prediction.
- How Often Can a Prediction Set Be Empty? Conformal Prediction and Turán's Problem.
- Which Fixed Lists of Permutations Are Valid for Every Statistic? Only Groups, and One Level Decides.

Extended:

- The Price of Pooling Two Exact Observers Depends Only on the Likeliest Values. New Theorem 6.5: the exact loss that a last observer can cause against several bits, for every joint law of the bits that is independent of the question. No released statement or number has changed.

References to other chapters added in:

- Distribution-Free Coverage with Independent Coordinates: Permutation Grids and Latin Hypercubes.
- A Stationary Wonham Filter Is Reversible Only If Its Signal Is Independent Ladders in Orthogonal Channels.

## v0.67.0

One new chapter.

- The Price of Pooling Two Exact Observers Depends Only on the Likeliest Values.

## v0.66.0

One new chapter.

- Distribution-Free Coverage with Independent Coordinates: Permutation Grids and Latin Hypercubes.

Extended, with two new results:

- A Stationary Wonham Filter Is Reversible Only If Its Signal Is Independent Ladders in Orthogonal Channels. A sensor that satisfies the conditions of the theorem on sensors is the belief itself in shifted coordinates. The entropy production rate of the belief is finite exactly if the belief stays in an exponential family. The short statement of the theorem on sensors now names the hypothesis that the signal differences span the space of the observations; the theorem in the chapter had it.

## v0.65.0

One new chapter.

- A Stationary Wonham Filter Is Reversible Only If Its Signal Is Independent Ladders in Orthogonal Channels.

Credits and remarks on sources corrected or added in:

- The Price of a Nat: Tracking a Stationary Signal without Back-Action or Joint Motion.
- Curiosity That Never Loses by a Free Clue.
- Under Gaussian Noise, Constant Finite Posterior Entropy Forces a Gaussian Signal.
- Which of Two Symmetric Sensors Tells More about a Hidden Bit: Patterns in the Number of Reads.
- The Curious Gambler: As Preferences Weaken, a Worse Arm Costs Half a Nat per Unknown Parameter.
- Never Certain: Finite Deterministic Machines as Exact Bayesian Filters with Positive Beliefs.
- When Signs of Direct Effects Guarantee Faithfulness.
- How Many Extra Patients Explain the Data?
- When Can Two Adaptive Surveys Be Merged?

## v0.64.0

Two new chapters.

- When Signs of Direct Effects Guarantee Faithfulness.
- How Many Extra Patients Explain the Data?

## v0.63.0

Two new chapters.

- When Can Two Adaptive Surveys Be Merged?
- What Experiments Tell about Individuals.

## v0.62.0

Four new chapters.

- The Curious Gambler: As Preferences Weaken, a Worse Arm Costs Half a Nat per Unknown Parameter.
- Which of Two Symmetric Sensors Tells More about a Hidden Bit: Patterns in the Number of Reads.
- Never Certain: Finite Deterministic Machines as Exact Bayesian Filters with Positive Beliefs.
- Entropy Production of Linear Diffusions and Half-Spin Representations.

## v0.61.0

Three new chapters.

- The Price of a Nat: Tracking a Stationary Signal without Back-Action or Joint Motion.
- Curiosity That Never Loses by a Free Clue.
- Under Gaussian Noise, Constant Finite Posterior Entropy Forces a Gaussian Signal.

## v0.60.0

The working notes now have one PDF for each part. The numbers of chapters, sections, theorems and equations are unchanged. Tables and figures are numbered within each part.

## v0.23.1

The abstract of the volume names the subjects of its parts instead of every chapter title. No chapter has changed.

## v0.23.0

One new chapter: Exact Sampling from Random Pairwise Comparisons: For Bounded Ratios Along Edges, the Inverse Spectral Gap Suffices up to Logarithms. Under two assumptions of Fotakis, Kalavasis and Tzamos it removes the factor n² from their bound for exact sampling from pairwise comparisons, which answers their question whether the bound is tight. Only orders are claimed; the constants in the proofs are large. The chapter on duels points to it. No earlier theorem or proof has changed.

## v0.21.0

Two chapters are extended.

"To Choose Exactly Among Many by Duels" is extended. It now shows that order n² samples are necessary if the pairs are random and cannot be chosen and the method is exact for all positive weights, which answers the question at the end of the chapter. It gives the law of the number of pairs drawn, and a method of order m duels when one candidate has at least half of the weight, and it credits a sampler for three candidates to Fotakis, Kalavasis and Tzamos. No released statement has changed.

"One Random Experiment Gives Exact Samples at Every Temperature, and Its Changes on Cooling Measure the Singularity" has a new Section 3.3. The race samples all laws on the shortest path in the Fisher-Rao metric between any two laws at once, from at most 13 exact draws from the two laws on average, if the ratio of their densities can be evaluated, and the sample changes fewer than 1.39 times on average. The mixture path has the fewest changes. A remark says what the bound by the Fisher length loses, as a transport distance. The theorems and proofs published earlier are unchanged, and no number of a theorem or an equation has moved.

## v0.20.0

One new chapter: To Choose Exactly Among Many by Duels, Let the Loser Take the Winner's Label: With Random Pairs, Each Pair Duels Once on Average. It extends the chapter on exact verdicts by races from two hypotheses to many. Its constants for data are of theoretical value only. A remark for exact sampling from pairwise comparisons: for uniform pairs the exact mean number of samples of a known algorithm is found, and fewer samples suffice for bounded ratios. The chapter on races has a pointer to it. No earlier theorem or proof has changed.

## v0.19.0

Three chapters are extended.

"More Reversible Chains Can Replace Longer Ones, at a Rate Given by a Slice of a Disc" is extended. It now proves that with a known gap g, N reversible chains longer than log N/(pi g) by a fixed factor, averaged with weights of both signs, are for large N, small g and the worst function and chain more accurate than the mean of N exact draws. By the bound the factor must exceed 1 + 2 pi/log N, which is 1.45 at a million chains, and for some functions an ordinary average after a burn-in is better. The chapter also explains the disc by harmonic measure, and finds the limit of the bias exponent at fixed noise. The theorems published earlier and their numbers are unchanged.

"One Random Experiment Gives Exact Samples at Every Temperature, and Its Changes on Cooling Measure the Singularity" has two new sections. Section 3.2 bounds the expected number of changes of the race by the Fisher length of the path divided by the square root of three, for every smooth path of densities, and says when this is an equality. Section 5.2 shows that a few independent runs estimate the evidence at all temperatures up to n at once; for analytic losses the number of runs is of order log log n at fixed accuracy, and this estimate needs that order. Bounds for all temperatures at once are due to Huber and Schott, and Harris and Kolmogorov have sharper ones for finite spaces. The theorems and proofs published earlier are unchanged, and no number of a theorem or an equation has moved.

"The Roots of a b-Function Give the Law of a Likelihood Ratio, the Volume of an Orbit and the Degree of a Variety" has an addition at the end of its section on the null law, about small values. The least root of the b-function gives the exponent of the law at zero, and its multiplicity the power of the logarithm. There is an upper bound with an explicit constant when the law is a product of independent Beta variables. For a random three-qubit state the three-tangle is at most t with probability at most (105/8)t², which is an asymptotic equality as t tends to zero, with a relative error of order t log(1/t). No published statement, proof or number has changed.

## v0.18.1

A credit. In "Averaging Rounded Readings" the algebra behind the transport identity is standard for charges on a line in a uniform background, and the introduction now says so, with a reference to Flack, Le Doussal, Majumdar and Schehr. The introduction of the part says how the newer chapters touch, and "The Best Uniform Gain Is a Spectral Gap" points to the chapter on semisimple groups. No theorem or proof has changed.

## v0.18.0

One new chapter: Averaging Rounded Readings: Within One Step, the Excess Error of Independent Shifts Is a Squared Transport Distance. For the plain average it gives the exact error of independent shifts added before rounding, and the best law among them, and compares them with a finite stock, with equally spaced shifts, whose optimality is a known elementary bound, and with shifts chosen from earlier readings; the equally spaced shifts stay best under noise that is a scale mixture of centred normal laws. The earlier chapters are unchanged.

## v0.17.0

"Exact Randomisation Tests with Balanced Re-Draws and the Existence of Designs" has two new sections. Section 9 treats numbers n of units that are even but not divisible by four: with re-draws as close to balance as possible, a valid test compares at most 10 assignments for six units and at most n+2 for n at least 10. The bound on such sets of assignments is due to Cheng and Tang, and the values for 14 and 18 units to Morales, Bulutoglu and Arasu, in the theory of supersaturated designs. Section 10 asks when an exact test of a fixed size needs no coin. With a uniformly random real assignment this is so exactly when all assignments split into sets of that size in which any two may be compared. At the largest size this happens for 8 and 12 units in two equal arms, and it fails for 3 treated units of 7 when every re-draw shares exactly one treated unit with the data, where one fair coin toss is enough. The test on all assignments needs no coin. The large set of planes for 25 units is due to Howe, Huffman, Kohlmeyer and Kruer. The conclusion is now section 11. The chapter on the light cone says in one more sentence how its proof in L^p differs from Ostrogorski's. The statements published earlier are unchanged.

## v0.16.0

New chapter: In the Light Cone, Hardy's Inequality for the Wave Operator Has Constant One in Every Dimension. It concerns smooth functions with compact support in the open cone. Outside the light cone the best constant depends on the parity of the dimension, and for even dimensions from four up there is no such inequality. For symmetric cones of rank at least three the proof uses Helgason's Plancherel theorem. The larger weight inside the light cone rests on an inequality of Akutagawa and Kumura, and the method in L^p is Ostrogorski's.

One addition. "The Best Uniform Gain Is a Spectral Gap" has a new corollary at the end of its section on amenable groups: the exact best uniform gain for families of Wishart type on every homogeneous convex cone, by the numbers that Vinberg attached to the cone. One sentence in the introduction points to it. The theorems and proofs published earlier are unchanged, and no number has moved.

## v0.15.0

"Calabi's Metric Comes from an Exponential Family Only up to Dimension Nine" has a new section. It gives sharp bounds for the holomorphic sectional curvature in every dimension from two up. It shows that each of Calabi's positivity conditions of fixed order at the centre still holds in real dimensions just above the real threshold, and again in all large dimensions. It proves without a computer that positivity fails at every scale in all sufficiently large dimensions; for flat immersions and integers from 97 up this is due to Caibăr, Loi and Mossa. The chapter on cubic variance functions now says that nonpositive curvature is not sufficient outside its class. The theorems and proofs published earlier are unchanged.

## v0.14.0

New chapter: Adding Real Numbers in One Pass Without Random Choices Takes Twice the Memory of the Answer. For N real numbers from [0,1] and an error of at most delta ≤ 1 the memory is 2 log N + log(1/delta) bits up to a constant, so only the term log N is doubled; the upper bound is known in substance from work of Alur et al. on products of probabilities, and machines that make random choices are not treated.

New chapter: An Exact Verdict by Races Costs N² While the Evidence Is Undecided and Order N Once It Decides. It counts votes of single observations, not simulated data. For observations with equal coins its lower bound is due to C. D. Long.

New chapter: More Reversible Chains Can Replace Longer Ones, at a Rate Given by a Slice of a Disc. In a black-box model with a known gap it gives the leading exponent of the best worst-case error from many short reversible chains, and a floor for every number of chains, which can be much higher without reversibility; the lower bounds are statements about exponents and are empty at ordinary sizes. The earlier chapters are unchanged.

## v0.13.0

One new chapter: How Few Points Keep a Mixture Likelihood: A Logarithm Times a Capacity. For normal mixtures with variance one and means in a bounded interval it gives the leading term of the least number of weighted points, or of reweighted observations, that keep every log likelihood; the upper bounds are known in substance, and the cost of finding the points is not treated. The earlier chapters are unchanged.

## v0.12.0

One new chapter: One Random Experiment Gives Exact Samples at Every Temperature, and Its Changes on Cooling Measure the Singularity. It continues the chapters on simulated tempering and on annealing. Its bounds on the number of proposals need an explicit coordinate atlas, and the cost of finding one is not counted. The earlier chapters are unchanged.

## v0.11.0

One chapter is extended and has a new title: With Nondegenerate Zeros, Annealed Importance Sampling Takes Log-Squared Total Time, with a Constant No Run Reveals (before: Weighted Annealing Estimates Normalising Constants of Analytic Losses in Log-Squared Time, with a Constant No Run Reveals). It now bounds the variance of the weights for every ladder of temperatures and all run times. In the clock in which the drift does not depend on the temperature, a total time of order (log n)^2 for each run is enough if the zero set of the loss is a disjoint union of closed submanifolds and the loss is nondegenerate normal to it, and a time of order n is enough for every real analytic loss. For sin^2 x on the circle the order (log n)^2 is necessary for runs with bounded relative variance. The chapter also says when a single importance step is cheaper than annealing. The times are those of the exact diffusion, started in equilibrium; the constants depend on the loss, are not known, and a run does not reveal them. Six published statements are extended and none is weaker. Some numbers in the chapter have moved. The chapter on simulated tempering now mentions the shorter pilot. The chapter also credits Iba (2001), who suggested adding resampling to annealed importance sampling.

## v0.10.1

The stored output of the check program of the chapter on b-functions is now included. No text has changed.

## v0.10.0

One new chapter: The Roots of a b-Function Give the Law of a Likelihood Ratio, the Volume of an Orbit and the Degree of a Variety.

One correction. The chapter on random walks, permutations and tableaux wrongly said that the dimension of a walk never changes the least order of the recurrence for its moments. This fails for steps 1, 1, 2, 3, whose orders in dimensions 1, 2 and 3 are 4, 6 and 3. No theorem depended on the sentence. The chapter now also credits our earlier paper on planar walks (doi 10.5281/zenodo.25156682), which has the planar case for all step lengths, and Dumitraşcu and Suciu (arXiv:2607.25160), who have the least orders for unit steps in the plane and for closed lattice walks. The theorems and proofs published earlier are unchanged.

## v0.9.0

One new chapter: Weighted Annealing Estimates Normalising Constants of Analytic Losses in Log-Squared Time, with a Constant No Run Reveals. It continues the chapter on simulated tempering and uses one lemma of it. The chapter on simulated tempering now points to it for a way to find the level constants, with a warning: the size of the pilot depends on the loss, and a pilot that is too small can fail without a sign. The theorems and proofs published earlier are unchanged.

## v0.8.0

One new chapter: Which Surplus Clusters Stay Hidden: Components of Different Widths. Three chapters are extended. "How Many Clusters a Bayesian Mixture Finds" now describes the posterior mode and a size threshold that recovers the true number in the limit, with a warning about small samples. "Exact Randomisation Tests with Balanced Re-Draws and the Existence of Designs" now bounds the size of the test that uses all balanced re-draws, and is linked to the chapter on joint tests. The chapter on simulated tempering now shows that an effective sample at the target level takes time of order at most (log n)^2, and its remark on annealing is made more precise. The theorems and proofs published earlier are unchanged.

## v0.7.0

One new chapter: With Balanced Weights, Simulated Tempering of Analytic Losses Relaxes in Log-Squared Time. It continues the two chapters on Langevin sampling, and has a section on the physical reading, with finite spin systems and lattice gauge theories as examples. The earlier chapters are unchanged.

## v0.6.0

One new chapter: Exact Randomisation Tests with Balanced Re-Draws and the Existence of Designs. Two chapters are extended. "The Cost of Symmetry on a Semisimple Group" now gives the cost for every translate of a round noise law, with a closed formula for matrices of determinant one, and treats all left-invariant loss functions. "An Exact Gain over Maximum Likelihood on Gaussian Trees" now finds the bottom of the Fisher spectrum for a class of trees that contains the stars, and shows from which sample size on an explicit estimator has the best possible uniform gain. The chapter on Rényi entropy credits Eriksson with the exact range of orders for the heat flow on Euclidean space. The theorems and proofs published earlier are unchanged.

## v0.5.1

Related work is added to three chapters, after a comparison with recent preprints. The chapter on formulas for the logistic regression estimate describes more exactly which models are covered by the earlier theorem of Adam Guetz (hexagonmath.org/2612.04335v1), among them two factors without interaction, and cites work of Okamura and Sivarajan. The chapter on lattice gases credits Sivarajan (hexagonmath.org/2612.04051v1) with the count of six solutions for the Ising model on the triangle. The chapter on cubic variance functions cites a theorem of Ercan. No theorem or proof has changed.

## v0.5.0

Four new chapters: how many clusters a Bayesian mixture finds, Langevin relaxation times on surfaces and for one-forms, the cost of symmetry on a semisimple group, and an exact gain over maximum likelihood on Gaussian trees. The chapter "The Worst Failure of Joint Tests Is a Shannon Capacity" has two new sections, on how much an experiment that is valid by itself can increase the inflation of another, and on the experiments that never do. The matrix facts behind them are known and credited there. The theorems and proofs published earlier are unchanged.

Priority is corrected in two earlier chapters. The identity behind "Evidence at Negative Sample Size Counts Data Sets" was displayed by Erik Panzer in slides of September 2025 and proved, for constant terms, by Christopher D. Long (hexagonmath.org/2612.02228v1, 15 December 2026); the chapter now presents its argument as another proof, obtained independently, and says what it adds. The chapter on the squared Wasserstein distance credits Toru Tanaka (hexagonmath.org/2612.03848v1, 18 December 2026), whose theorem implies its corollary on uniform selection, and Khot and Naor (2009) for three coordinates. The chapter on sums of powers of binomial coefficients credits Francis Brown and Erik Panzer for common recurrences of integrals and constant terms of Feynman graphs.

## v0.4.1

The priority of Khai-Hoan Nguyen-Dang, "Minimal recurrences for binomial power sums" (hexagonmath.org/2611.00019v1, 2 November 2026), is acknowledged. That preprint already proves the least orders of recurrences for the ordinary and the alternating sums of powers of binomial coefficients, for all powers. The chapter on these sums now presents its argument as another proof, obtained independently, and no longer claims the theorem as new. The chapter on random walks, permutations and tableaux credits the same preprint with the lower bound by singular points of a measure. No theorem or proof has changed.

## v0.4.0

One new chapter: The Worst Failure of Joint Tests Is a Shannon Capacity. The theorems and proofs of the earlier chapters are unchanged.

## v0.3.0

Eight new chapters: the best uniform gain as a spectral gap, least orders of recurrences for sums of powers of binomial coefficients, least orders for random walks, permutations and tableaux, evidence at negative sample size, repulsion in over-fitted mixtures, Langevin sampling times near divisors, the two meanings of universal optimality, and lattice gases with closed formulas. The theorems and proofs of the earlier chapters are unchanged.

## v0.2.0

Five new chapters: Calabi's metric and dimension nine, convexity of the squared Wasserstein distance to a normal law, formulas for the logistic regression estimate, ratio tests from random partitions, and cubic variance functions as associative algebras. The theorems and proofs of the earlier chapters are unchanged.

## v0.1.1

The DOI is added. The theorems and proofs are unchanged.

## v0.1.0

First version.
