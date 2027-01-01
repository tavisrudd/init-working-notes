# Probability, Geometry, and Computation: changes

## v0.221.0

- Identifying Symplectic Blocks from Their Spectra. For independent Haar symplectic blocks of known total quaternionic rank g ≥ 1, one exact expected count of paired angles at a prescribed cutoff determines the rank partition.
- Recovering Weighted Axes from a Frame Bound. For s ≥ 1 and s + 1 unit circle nodes with probability weights, a homogeneous degree-s lower frame bound 1 − ε relative to uniform probability, ε ∈ [0, 1), gives matching to a single rotated regular grid of axes within πε/2 radians, sharp uniformly over degrees and deficits.

## v0.209.0

- Added Nine-Matrix Rigidity of Two-Phase Weighted Swaps and Generic Fourier Lower Bounds. For any field K and integer N >= 1, proves that an exact two-phase weighted swap with nowhere-vanishing weights exists for an N x N matrix M over K if and only if M is monomially equivalent over K to the character table F_G of a finite abelian group G of order N with char(K) not dividing N and a primitive exp(G)-th root of unity in K, forcing all nine matrices to be invertible, nowhere-vanishing, and monomially equivalent to F_G; over an algebraically closed field k, pairs [I_N, H^T] with [I_N, H^{-1}] to transfer the Omega(JN sqrt(log N)) robust linear-circuit lower bound to batches of size N >= N_0 above normalized rectangle-price sum 1.98 (pinning the symmetric quadratic curvature threshold to approximately 0.452559) and to a single nonempty Zariski-open subset of every irreducible variety of N x N matrices (N >= 2) containing a matrix monomially equivalent to F_G (char(k) not dividing N); proves border two-phase weighted swaps require M invertible and nowhere-vanishing for all N >= 2 and are characterized by this condition for N = 2 (char(k) != 2); determines exact N = 2 homogeneous weighted and unweighted phase counts (2, 3) for cross-ratio -1 and (3, 4) otherwise over k (char(k) != 2), with the three-copy unweighted obstruction descending to every field K with char(K) != 2 and two-copy C_{H_2} synthesis holding over K iff -1 is a square in K; and classifies invertible M over k whose monomializer spans k^N as direct sums of abelian character tables with char(k) not dividing block orders, forcing monomializer span dimension at most |G| - 1 for every non-abelian Peter-Weyl matrix (char(k) not dividing |G|) in every representation basis, attained by odd dihedral groups D_n (n >= 3).
- Added Uniform Monomial Generation and Linear-Rank Border Rigidity of Mixed-Order Kronecker Products. Upgrades Tomar's length-d(d-1) Zariski-dense monomial generation for GL(d, k) over any algebraically closed field k of arbitrary characteristic to exact surjectivity at every length m >= 2d(d-1), proves linear-rank Zariski-closure border rigidity at least eta_D N 2^(c_D sqrt(r)) at rank beta_D N and binary linear-circuit bounds Omega_D(N sqrt(r)) <= C_K(M) <= O_{eps,D}(N r^(1/2+eps)) (and Theta_D(N sqrt(r)) in characteristic 0) for every mixed-order Kronecker product M = A_1 otimes ... otimes A_k of invertible matrices of orders 2 <= d_j <= D with r >= 1 non-monomial factors (including all non-monomial Kronecker powers and the polar matrix P_k over F_2), gives explicit 24-copy F_4 and 64-copy F_16 monomial-word certificates between P_2 and F_{Z/3} oplus I_1, and gives a self-contained Hermitian Gram-determinant lower bound for arbitrary bounded coefficients M > 0 alongside Tomar's singular-value volume barrier for Z_n = P_1^(otimes n).
- Added Exact Linear-Circuit Complexity of Abelian Clifford Unitaries and Stabilizer Reshapings. For every finite abelian group A of order N and every Clifford unitary U in Cliff(A) with Z-to-X symplectic block B and image order M = |im(B)|, Pontryagin duality factors U up to permutation and diagonal unitary factors into I(N/M) ⊗ F(im(B)), yielding exact complex linear-circuit complexity Θ(N √(log2 M)) for M >= 2 (monomial for M = 1) with universal constants and joint rank-and-sparse error border robustness; for linear [2m, m, m+1]_q MDS-CSS codes (q = p^e, m >= 2), Zero versus Euclidean or Hermitian additive transversal type switches maximal physical complexity between O(q^(2m)) and Θ(q^(2m) √(2m log2 q)); and for any stabilizer state over F_q the bipartite entanglement entropy splits as (d_0 + r_phase) log2 p with reshaping complexity governed by r_phase, forcing cut-independent rank r_phase = k - me across all balanced cuts of any stabilizer AME(2m, q) state and an unavoidable barrier r_phase >= 1 across all local-Clifford bases for every qubit stabilizer AME(2m, 2) state (m >= 2).

## v0.208.0

- Extended Finite Tests for Weyl Sampling. For a known finite input law with positive atom masses p on a distinct ordered values, 2 <= m < a messages, normalized minimum adjacent input gap delta_gap > 0, and smallest contact level spacing Delta_ct > 0, proves that h >= C(p) max(1, Delta_ct / delta_gap) equiprobable public seeds (and unconditionally h >= C'(p) / delta_gap) suffice for attainment of the uniform-seed minimum variance V_h and almost-sure elimination of private encoder and decoder randomness at every optimizer, with a sharp 1 / delta_gap threshold order for every m >= 2 and positive masses on a = m + 1 atoms.

## v0.207.0

- Extended The Exact Cost of Finite-State Rounding. Adds Sections 4--7 on weighted deterministic finite-state rounding: exact continuous minimax cost under bounded weight decay, the exact three-step two-state phase diagram, general-S scale contention and multi-scale bottleneck lower bounds, strict output-alphabet dependence at N=3, S_1=S_2=3, exact K-grid payoff and odd-K stateless formulas with an O(1/K)-tight sandwich and product-grid obstruction, and an exponential deterministic--randomized state separation on the prime-profile weights of Chapter G28.
- Extended Finite Tests for Weyl Sampling. When the sixth-moment allowance A in [1, n] is unknown with m >= 2 messages per tuple and L >= 0 past independent tuples, the chapter characterizes the exact variance profiles achievable across dyadic scales A_s = min(16^s, n) under small marginal conditional mean error, determines the optimal competitive ratio Theta(1 + log_+((m + log n)/(m + 1 + log(1 + L)))), and proves that one-bit threshold probes and a horizon-free doubling-epoch online bandit rule match the full-history upper bound and eliminate the adaptation factor in multi-tuple estimation for T >= n rounds.

## v0.206.0

- Added Lipschitz Data on Finitely Many Points at Critical Smoothness. In even dimension d, 1-Lipschitz data on j points for the sup distance extend with derivatives of order 1 + d/2 of L² norm at most a dimensional constant times √j, whatever the distances between the points, and the growth √j is sharp.

## v0.205.0

- Extended Two Visits to a Hidden Spectral Law. For three ranks, at most fifteen points under the null and two sizes per run, the chapter gives the exponential rate at which the optimal gain approaches its supremum. The cap is the ceiling of δ^(−1/5) for squared order-one Wasserstein separation δ. The expected cut bound under every null is Cδ^(−2), with the small-separation limit taken before C grows.

## v0.204.0

- Extended Two Visits to a Hidden Spectral Law. The sharp two-size error bound now holds uniformly for arbitrarily many ranks. For a constant null law on at most fifteen points in any known finite dimension at least three, testing for a second moment of the order-one Wasserstein distance at least δ with a cut cap of at least δ^(−1/5) needs just two sizes per run at error one third and total cost O(δ^(−2)). For the larger error β the supremum of the limiting lower value of (1−3β) log log(1/δ) is 2 log 10. No fixed cost constant attains it.

## v0.203.0

- Extended Two Visits to a Hidden Spectral Law. For the second moment of the order-one Wasserstein distance in dimension at least three, with a sufficiently high cap and each error bound fixed below one third, matching the order for exact draws in total cuts takes two distinct budgets per run for eight through fourteen atoms under the null and three for fifteen.

## v0.202.0

- Extended Two Visits to a Hidden Spectral Law. The chapter determines the total cost of varying cut budgets under a cap and a fixed menu. For a null law on at most eight points in dimension at least four, consider separation in the second moment of the order-one Wasserstein distance. At fixed confidence with a sufficiently high cap, two sizes per run suffice to keep the total number of cuts of the same order as the number of exact draws needed. Even a randomized single size with adaptive stopping cannot attain this total cost.

## v0.200.0

- Extended Two Visits to a Hidden Spectral Law. For testing a constant law on at most s points against unrestricted alternatives separated in a transport moment, the chapter gives the sharp tradeoff between fresh cuts per draw and independent pairs. It identifies the minimum cut budget for testing at small separations and the budget that matches exact draws in sample order.

## v0.199.0

- Extended Two Visits to a Hidden Spectral Law. For fresh counts the chapter determines the minimax sample size for testing a constant law on at most s points against arbitrary random laws for which the mean of the a-th power of the order-p Wasserstein distance between independent epochs is at least δ. For s ≥ 2 allowing unrestricted support under the alternative leaves the rates unchanged. For a point mass under the null the power of inverse separation becomes max(1, p/a) for moment a of the order-p Wasserstein distance.

## v0.198.0

- Extended Two Visits to a Hidden Spectral Law. With fresh counts at the chapter's cut budget, the chapter gives the minimax sample size for testing constancy from independent pairs at every finite transport order and positive moment, including the confidence dependence for sufficiently small separation. For support bound s ≥ 2 the number of comparisons and arithmetic operations on the recorded data is linear in the number of pairs at fixed s.

## v0.196.0

- Extended Two Visits to a Hidden Spectral Law. For fresh counts the chapter gives sharp moment bounds from the largest excess probability of seeing the same rectangle twice. At the chapter's cut budget, testing constancy against an expected 2kth power of the order-k Wasserstein distance of at least δ takes order δ⁻² independent pairs for support bound s ≥ 2 and δ⁻¹ for s = 1 at error probabilities at most one third as δ tends to zero.

## v0.195.0

- Extended Two Visits to a Hidden Spectral Law. The fresh count estimate now holds with a constant independent of dimension at fixed support bound. The chapter determines the optimal moment orders at every finite Wasserstein order for counts and labelled rank bits with any fixed sets of shared cuts and ranks.

## v0.194.0

- Extended Fixed and Adaptive Samples of a Unitary Determinant. With q < n intensity queries and errors at most a sufficiently small multiple of r^n, the optimal number of candidates at matching radius 0 < r < 1 and fixed confidence strictly between zero and one is of order r^−(n−q). Knowing the determinant reduces the exponent to n−1−q. The chapter also gives the optimal worst-case success probability up to constant factors for every list size.

## v0.193.0

- Extended Fixed and Adaptive Samples of a Unitary Determinant. For every sufficiently small fixed positive failure probability, exactly n + 1 randomized intensity queries recover unitary spectra of size n with matching error O(ε^{1/n}) under absolute errors at most ε. A random choice of a block of fixed phases suffices. With n queries, at least one of two estimates attains that rate with arbitrarily high fixed confidence. If failure must tend uniformly to zero on a fixed finite menu, the deterministic counts persist.

## v0.192.0

- Extended Finite Tests for Weyl Sampling. For a known finite input law and exact conditional means, a quadratic allocation of the gaps between inputs gives the minimum output variance at every uniform public seed size. For two messages and three inputs, a deterministic optimum exists exactly when a fixed interval contains a fraction with the seed size as denominator. With equally likely inputs 0, 1 and 11, private coins are necessary at eight seeds, unnecessary at ten and necessary again at fourteen.

## v0.191.0

- Updated Finite Tests for Weyl Sampling. For each fixed finite score law with at least two available messages and more values than messages, sufficiently many equally likely shared seeds make every encoder minimizing output variance subject to exact conditional means deterministic given its input and seed.

## v0.190.0

- Updated Fixed and Adaptive Samples of a Unitary Determinant. For the sharp matching exponent under bounded intensity errors, the minimum deterministic adaptive counts over fixed finite menus are 2, 3 and 5 in the first three dimensions and the integer part of three halves of the dimension thereafter.

## v0.187.0

- Updated Finite Tests for Weyl Sampling. With fresh independent tuples and the stated finite cosine tests, programmable comparisons need at most a logarithmic factor more tuples in the one-bit upper bound when the tests stop at four factors. The chapter gives matching bounds on worst-case second score variance by message size under small root-mean-square conditional mean error.

## v0.185.0

- Add Finite Tests for Weyl Sampling. For fresh independent draws, the one-bit decoder retains its sample bounds under explicit moment tests through frequency Cn², with four factors for uniform ranks and six for programmable ranks. The obstructions concern its bias and variance.

## v0.181.0

- Added “The Exact Cost of Finite-State Rounding”. For deterministic immediate rounding with a free clock and no history beyond the prescribed states, we give the common optimal worst error for the final sum and all prefixes on the full interval between equally spaced output levels and on uniform subdivisions.

- Added Two Visits to a Hidden Spectral Law, with the sharp cut threshold for detecting variation between laws with bounded support size per epoch and separate transport bounds for fresh and synchronized designs.

## v0.178.0

- Added Sparse Spectral Laws from Repeated Counts. For laws on at most s sorted n-tuples in the unit interval, the joint law of independent uniform cuts and counts on one draw gives a sharp exponent 1/k from total variation to Wasserstein distance of order k at the least sufficient cut count k. Comparisons at independent recorded uniform ranks give the same exponent with an extra factor n^k in the bound on the kth power of the distance.

## v0.176.0

- Added Fixed and Adaptive Samples of a Unitary Determinant. For arbitrary unitary spectra of size n ≥ 1, exact squared determinant magnitudes on the circle require 2n fixed or n + 1 deterministic adaptive samples in the worst case. With known absolute error bound ε per squared magnitude, n + ⌈n/2⌉ adaptive samples suffice for bottleneck chord error O(ε^(1/n)). The exponent is sharp even with full-circle data.

## v0.172.0

For a spanning circuit in real dimension n ≥ 3, the minimum switch support over choices of one further distinct direction is 3·2ⁿ − 4 over every nontrivial abelian group, with an exact correction depending on parity and 2-torsion for the prescribed sum of two normalized generators.

## v0.164.0

Zonotope Deformation-Escape Vertex Jumps and the Universal Abelian-Group Forced-Product Converse (chapter zonotope-deformation-escape-jumps): proves the universal +(d - 1) new-ray vertex-jump bound for all d-polytopes (d >= 2) and simple-polytope deformation escape; establishes the exact deformation-escape vertex-jump dichotomy for spanning-circuit zonotopes Z(U) in R^d (d >= 3) separating sharp linear unrestricted escape (2^(d+1) + d - 3, attained by vertex truncation) from sharp exponential same-facet-normals escape (5 * 2^(d-1) - 4, attained by a triangle summand), together with a 3-dimensional non-2-cubical counterexample to +(d - 1); and proves the universal abelian-group forced-product converse and empty support-size window (2^(d+1), 9 * 2^(d-2)) for vanishing U-X-rays on R^d, yielding the sharp 2-torsion minimum-support dichotomy and the deformation-escape support obstruction.

## v0.163.0

- Harmonic Four-Direction Support Spectrum Dichotomy and Permutation X-Rays (chapter harmonic-four-direction-dichotomy): proves over any field of characteristic 0 that harmonic four-direction frames forbid arbitrary-weight ghosts of support size 9 or 10 (and integer ghosts of l_1-norm 10), determines the complete binary half-support spectrum dichotomy (Z_{>=4} \ {5} for harmonic cross-ratios versus Z_{>=5} for non-harmonic cross-ratios, identically on Z^2 for rational directions) together with D_4-rigidity at support 8, proves that the exact Hamming-distance spectrum of distinct permutations sharing diagonal and anti-diagonal X-rays (over all N >= 1) is Z_{>=4} \ {5}, and establishes sharpness of the characteristic exclusions p in {3, 5} (with |K| >= 9 at p = 3) for five-line two-point ghosts of the canonical harmonic frame.
- Vertex-Supported Switching Polynomials: Automatic Integrality, Rank-Two Rigidity, Partition-Simplex Families, and a Graphic Zonotope Bridge (chapter vertex-supported-switching-polynomials): proves nonzero flat inheritance and metric-free automatic chamber integrality, gives a self-contained metric-free classification in R^2 and for all rank-2 flats, constructs the irreducible Partition-Simplex configurations S(P) in every even dimension d >= 2 (non-simplicial and non-ellipsoidal for d >= 4), and records the graphic-zonotope bridge to Hladky-Kral'-Schauz (2010).
- Post-Product Support Gaps and Exact Three-Dimensional Spectrum for General-Position Discrete Tomography Ghosts (chapter post-product-support-gaps): proves for d+1 general-position directions in R^d that d=3 forbids Z-valued ghosts of L^1 norm 18 with exact binary/L^1 spectrum Z_{>=8} \ {9} for rational directions, and every d >= 4 forbids binary half-supports in (2^d, 2^d + 2^{d-2}).

## v0.162.0

Abelian-Group Forced-Product Converse, Sub-Threshold Parity Dichotomy, Matroid Circuit Threshold, Exponential Gap, and Convex-Lattice-Set Obstruction for Spanning (d+1)-Frames (chapter abelian-forced-product-converse): classifies all nonzero finitely supported S-switches F : F^d -> M of support at most 2^(d+1) for spanning (d+1)-frames S in F^d (d >= 3, ordered field F, nonzero abelian group M) with matroid circuit rank r >= 3, establishing a sharp sub-2^(d+1) parity and 2-torsion dichotomy, an abelian-group forced-product converse at support 2^(d+1) that holds if and only if r >= 3 (lifting to torsion-free abelian group domains G for general-position frames), a universal exponential support gap (2^(d+1), 9*2^(d-2)), the exact discrete Radon spark over any field, and a convex-lattice-set switching obstruction forbidding |K_1 \ K_2| = 2^d for rational frames with r >= 3.

## v0.161.0

B51. For each sufficiently large number of independent draws from one law on five-packs of eight coupons with equal coupon marginals, we determine the unique law up to relabeling that maximizes the probability of an incomplete collection.

## v0.159.0

B50. For independent uniform draws from a nonempty family of distinct five-packs giving all eight coupons equal chances, the largest mean collection time is 123/35 draws, and no 2-design attains it.

## v0.153.0

B1 requires at least two readings for the equality criterion and distinguishes errors attained by centred offsets from optimal errors.

B10 corrects the two-mode example, specifies the sampling assumptions for the subset bound and requires continuity when evaluating the Fourier test on atoms.

B11 corrects the randomised memory argument and specifies the dependence on sample size and the treatment of small finite supports.

B31 counts variables in the union of minimal blocks at an input.

B33 specifies the initial law for the ring example and the observation available to the memory.

B39 specifies the height normalization and separates finite checks from a proposed valuation formula.

B40 corrects the reciprocal coordinate in the elliptic reduction and distinguishes order bounds from minimality.

B49 states the joint limit and rounds numerical upper bounds upwards.

## v0.151.0

B3 corrects the credit for the concentration inequality, treats a zero product separately and states the error ranges and order of limits. A rational checker verifies the lower bounds for two inputs and widths two through five.

B6 distinguishes varying temperature at fixed disorder from varying both together, specifies when the sign is strict and illustrates the reduction of a path to a single interaction.

B30 credits the identification of proper stable sets with cores of deductively closed Lockean families, specifies the probability laws and locates the separation example at threshold 3/5.

## v0.111.0

One new chapter:

- Dual Log-Partition Compression, Explicit Constants, and Lee--Yang Pinch Points: with A = BR, completing the square identifies uniform log-partition compression on balls of radii B and R with compression of the mixing law of a Gaussian mixture; in one dimension the worst-case number of atoms for error delta is of order sqrt(A log(1/delta)) for large A, with leading constant between 0.450158 and 2.778041 (at most 5.556081 for atoms from the support), the lower bound holding for signed weights and arbitrary real exponents; in dimension d >= 2 there is an explicit lower bound for positive rules, with upper bounds for product measures and a global moment bound; near the Lee--Yang edge of the Ising chain and the Curie--Weiss model, polynomials need a degree whose factor of log(1/epsilon) grows like the inverse edge distance as epsilon tends to 0, a conformal rational quadrature has a logarithmic factor, and for the chain rational functions of degree O(log(1/epsilon)^2) suffice uniformly in the coupling.

No released statement or number has changed.

## v0.109.2

Changed:

- A Function on the k-Cube with Median Zero Changes by a Share of at Least Order (log k)/k in Some Direction, However Large Its Values: credit added to Cordero-Erausquin and Eskenazis for an inequality without a bound on the function, and a new remark at the end of the section on bands: up to constants the theorems on median zero and on a share of zeros also follow from Talagrand's inequality for real functions.

No released statement or number has changed.

## v0.109.1

Changed:

- Agreement without Communication under Exact Coarse Projections, Multi-Modulus Marginals, and Zero-Delay Sequential Protocols: credits added to Friesecke and Penka and to Yadav and Shkel for the bounds on the greedy coupling; the inequality is no longer among the results for which no earlier source was located.

No released statement or number has changed.

## v0.108.0

One new chapter:

- Agreement without Communication under Exact Coarse Projections, Multi-Modulus Marginals, and Zero-Delay Sequential Protocols: for finitely many observers of finitely many independent classical sources with cover number W > 1, proves that the exponent of the best chance of agreement on n copies of a law, with a fixed total variation error but an exact image under a coarse map pi, is (W - 1) max(H(X), H_{1/W}(pi(X))), with one-shot bounds, exponentially small errors and conditions on all coordinates of a finite product; proves that for a finite alphabet the exponent of protocols that answer step by step from fresh sources, knowing only the earlier common answers, is the least relative entropy from the law to a vector of one-step agreement chances, and that it equals (W - 1) H(q) if and only if the law proportional to q^W attains the one-step bound; and derives consequences for odd cycles, for sources watched in pairs (projective planes) and for laws on two values on the triangle, with two bounds for a fair bit that do not meet.

No released statement or number has changed.

## v0.106.0

Changed:

- Near-Torsion Sensitivity, Dual-Slack Laws, and Conditioning of Optimal Polynomial Designs: credits added for the approximation of sets of intervals by polynomial inverse images, to Bogatyrëv, Totik and Peherstorfer.

- Symmetric Four-Interval Rational Designs, Design-Cube Faces, and Higher-Genus Pullbacks: the credit to Imhof and Studden names their case of two intervals.

No released statement or number has changed.

## v0.105.0

Two new chapters:

- Symmetric Four-Interval Rational Designs, Design-Cube Faces, and Higher-Genus Pullbacks: which symmetric sets of four intervals with rational endpoints are inverse images of an interval under a polynomial, with elliptic curves for the periods 6 and 8, the dimension of the set of optimal designs, and pullbacks to five intervals.

- Near-Torsion Sensitivity, Dual-Slack Laws, and Conditioning of Optimal Polynomial Designs: how optimal designs on several intervals change near the sets on which they are not unique, which vertex of the design cube is selected, and how far a nearly optimal design can be from an optimal one.

Changed:

- Optimal Polynomial Designs, Periodic Jacobi Rings, and Poncelet Polygons: a paper cited as a preprint is now published, one author order is corrected, and the two-interval equations of Schiefermayr (2007) are credited.

No released statement or number has changed.

## v0.103.0

One new chapter:

- A Function on the k-Cube with Median Zero Changes by a Share of at Least Order (log k)/k in Some Direction, However Large Its Values.

No released statement or number has changed.

## v0.101.0

One new chapter:

- Exact Local Smith Invariant Factors and Dyadic Branching of Tree Ising Odd-Walsh Interfaces.

Extended:

- Two-Band Quartic Logarithmic Capacity and Elliptic Néron Heights: new Section 6 bounds the Smith invariant factors over the integers of Hankel matrices of integral quadratic formal series with no rational root over any prime residue field (passing across all primes from known field-level bounds to prove integral rectangular primitivity of M(n, n+b) and the sharp half-degree bound on nonunit Smith factors), proves in the integer Somos-4 family that M(n, n+1) admits an integral right inverse if and only if gcd(1 - c, d) = 1 (forcing cyclic Smith normal form with last invariant factor equal to the determinant magnitude), and as an elementary application in the two-band coprime regime realizes the rescaled Hankel blocks as past-future cross-covariances of stationary real Gaussian processes.

- Periods, Picard-Fuchs Order Drops, and a Noncongruence Subgroup in Student-t Marginal Likelihoods: new Section 6 classifies all positive rational parameters where the relative boundary class on the symmetric three-observation elliptic quotient is torsion as t = 1/2, 1/8, and 1/20 (exact orders 4, 5, and 6), gives exact complete elliptic integral closed forms with rational Weierstrass zeta offsets at those three points, proves global non-integrality of the j-invariant (hence non-CM) and places every positive rational parameter into the known 4-versus-6 dimensional 2-adic Galois dichotomy on the relative cohomology, and adds a conditional algebraic-independence corollary depending on Theorem 7.3 of a machine-produced December 2026 OpenAI preprint whose proof we have not checked and for which we know of no independent check.

No released statement or number has changed.

## v0.100.0

Two new chapters:

- Exact Quasi-Stationary Ensembles under Finite Free Deconvolution.
- Adaptive Finite Free Deconvolutions, Selection-Bias Rigidity, and Coupled Stream-Function Policies.

No released statement or number has changed.

## v0.99.0

One new chapter:

- Cube-Root Excess Memory for a Fixed Parity Bias in Stationary Finite Markov Chains.

In the chapter on two-band capacity: the formula for the Hankel determinants is credited to Yura (2015) and the recurrence to Wang and Zhang (2024); the normalization of the local height is stated. In the chapter on merging two states: credits for the symplectic half-graph and for a constant from matchings in random trees.

The heading of the theorem on Hankel determinants now names Yura and Wang and Zhang; no released statement or number has changed in content.

## v0.97.1

In the chapter on Student-t likelihoods: credit for the lists of noncongruence subgroups of small index, which contain the subgroup of index 9.

No released statement or number has changed.

## v0.97.0

Two new chapters:

- Two-Band Quartic Logarithmic Capacity and Elliptic Néron Heights.
- Periods, Picard-Fuchs Order Drops, and a Noncongruence Subgroup in Student-t Marginal Likelihoods.

Extended:

- What It Costs to Merge Two States of a Driven Markov Chain: adds a new section using non-normal symplectic half-graphs, the reduction modulo p of Conway's topograph, depth-k local peeling, bounded-differences concentration, and signless-Laplacian balancing to sharpen both upper bounds on the second term from 2 (liminf) and 2 sqrt(2) (limsup) to limsup at most (sqrt(6) + sqrt(2))/2 (about 1.931852), against a uniform-degree floor of 4 sqrt(2)/3 (about 1.885618) inside this family. Adds exact computer-assisted quadratic-residue witnesses reaching n^(3/2) delta_n at most 1.942705 at n = 264, 1.927470 at n = 480, and 1.897935 at n = 5304, verified by two independent standard-library Python scripts.

No released statement or number has changed.

## v0.94.0

Two new chapters:

- What Changes Together Must Be Seen Together: When Exact Partial Views of a Markov Chain Force the Whole to Be Exact.
- If the Net Flow Connects All States, the Stationary Law and Its Responses to Barriers Reveal All Rates of a Markov Chain up to Clocks.

In the chapter on slowing one step of a driven ring: a remark now says that the question "in state i?" at an end i of the slowed step shows the direction of the net flow through this step without further knowledge of the machine, with credit to earlier sources of the formula.

No released statement or number has changed.

## v0.92.0

One new chapter:

- Independent Sources Watched t at a Time: The Best Chance of Agreement on N Equally Likely Answers.

Extended:

- How Often Observers of Independent Classical Sources Can Agree without Communication: The Best Chance for Every Law of the Common Output, up to a Constant Factor. New at the end of Section 2: the bound for all laws is equivalent to one inequality for single events, and if there is only one optimal packing, to Finner's inequality for this packing; the bound holds for independent quantum sources of finite dimension, by an inequality of Renou et al. and Wang. New at the end of Section 4: uniform laws attain the bound after finitely many copies, and the price if an error in the law is allowed. New at the end of Sections 6 and 7: laws that never attain the bound, coins and dice, and a bound for the constant. No released statement or number has changed.

No released statement or number has changed.

## v0.91.0

Two new chapters:

- How Many Chances Force a Dirichlet Law of the Shares if a Sample and One Shared Coin Choose the Blocks?
- Repairing Two Summaries of a Reversible Chain at Once Costs at Most 2π Times the Defect over an Angle Gap, in Operator Norm with Signed Entries.

Extended:

- Any d-1 Observers Can See Only Coin Tosses While All d See the Arrow of Time. Theorem 4.8 now holds for all rates in [0, infinity], where it was stated for finite rates: two yes/no observers of a chain with four states who together determine the state can have any two rates that are at most the rate of both together. New Lemmas 4.9 and 4.10 prove the infinite case.

Extended:

- Every Two-Way Block Law of an Ergodic Record Allows Arbitrarily Small Irreversibility Rates. New Corollary 4.4 and Theorem 4.5: if the joint probability of past and future events of a record is at most a given factor times the product of their probabilities, one word that is more than max(1, factor - 1) times as frequent as its reversal forces a positive irreversibility rate, with an explicit bound. No earlier statement changes.

Extended:

- On a Driven Ring, Every Yes/No Question Shows the Direction of Time Once the Right Step Is Slowed. New Theorem 4.5: the constant in the lower bound for the dissipation of a slow memory that decides between two resting laws is exact as the error tends to 0, if the clock of the memory is not counted. No earlier statement changes.

One released statement has changed, Theorem 4.8 of the chapter on several observers, which is now more general; no released number has changed.

## v0.90.0

Extended:

- Hyperbolicity Pullback, Exponential Survival, and Finite Free Deconvolution for Classical Beta-Ensembles. New Section 5 on rectangular finite free additive deconvolution ⊞_{p,q'}^{-1} for Wishart_p(q, I_p) (q, q' > p − 1), proving the exact pullback identity, the q = p + 1 characterization of quasi-stationarity for r ≠ x^p (with survival probability e^{-s_1/2} independent of q'), strict threshold comparisons P_{q,q'}(r) ≷ e^{-s_1/2}, conditional trace tilting, fixed-s_1 rank-one/isotropic extremality, and exact Exp(p q' / 2) survival under the reversed rectangular finite free heat flow at q = p + 1. The conclusion is now Section 6; no released theorem changes its number or wording.
- Optimal Polynomial Designs, Periodic Jacobi Rings, and Poncelet Polygons. New Section 6 proving the general-ℓ torsion equivalence E = E_N iff N[∞_+ − ∞_-] = 0, separating symmetric three-interval L_∞ non-uniqueness from the asymmetric case (with explicit rational counterexamples at N = 2 and N = 4), classifying all symmetric rational three-interval sets completely (m = 3 iff e_1 + e_2 = e_3 and m = 4 iff e_1^2 + e_2^2 = e_3^2 only, eliminating m = 6 and m = 8 by 2-isogeny descent), and exhibiting asymmetric integer-endpoint realisations of m = 5 on [0, 1] ∪ [25, 49] ∪ [64, 81] and m = 3. The conclusion is now Section 7; no released theorem changes its number or wording.

No released statement has changed. No released number has moved, except that the sections on limits of the two extended chapters are now Section 6 and Section 7.

## v0.87.0

One new chapter:

- On a Driven Ring, Every Yes/No Question Shows the Direction of Time Once the Right Step Is Slowed.

Extended:

- Every Two-Way Block Law of an Ergodic Record Allows Arbitrarily Small Irreversibility Rates. New Theorem 4.3: if the joint probability of past and future events of a record is at most a given factor times the product of their probabilities, the exact threshold, as a function of this factor, for the irreversibility of a block law above which a positive irreversibility rate is forced. A credit to Benoist, Jaksic, Pautrat and Pillet, whose bound for such records was missing. No earlier statement changes.

A pointer to the new chapter added in:

- Driven Markov Chains That Hide the Arrow of Time from Every Yes/No Question.

No released statement or number has changed.

## v0.86.0

One new chapter:

- The Same Yes/No Question Can Keep None, Part or All of a Driven Markov Chain's Entropy Production.

Extended:

- Any d-1 Observers Can See Only Coin Tosses While All d See the Arrow of Time. New at the end of Section 4: every assignment of entropy production rates to coalitions that is 0 for the empty coalition and does not fall when the coalition grows occurs, and what yes/no observers can do. No earlier statement changes.
- The Best Exponential Rate for Turning One Coin or Die into Another, for All Biases at Once. New Section 5: the regions of the chapter are the sublevel sets of the extremal function of the simplex, so that, whenever a uniform exponential tail is possible, the infimum of the possible rates is 2a/(1+a^2), where a is the rate of the best approximation of the output probabilities by polynomials. No earlier statement changes; the conclusion is now Section 6.

No released statement has changed. No released number has moved, except those of the sections on limits named above.

## v0.84.0

Three new chapters:

- Every Two-Way Block Law of an Ergodic Record Allows Arbitrarily Small Irreversibility Rates.
- Stable Belief in Random Credences: Kakeya Ranges, Simplex Volumes, and Default Logic.
- Actual Causation, Responsibility, and Three-Valued Hazards in Boolean Functions and Circuits.

A pointer to the new chapter on block laws added in:

- Driven Markov Chains That Hide the Arrow of Time from Every Yes/No Question.

No released statement or number has changed.

## v0.83.0

Extended:

- Three Boxes and the Arrow of Time. New Section 7: for every number n >= 4 of states, the best share of the entropy production that some three boxes are sure to keep, if their whole sequence is seen, is exactly 2/(n(n-2)), as for the counts of jumps.

A credit to recent work of Aznagulov added in:

- Driven Markov Chains That Hide the Arrow of Time from Every Yes/No Question.

One released statement has changed: Theorem 5.2 of the chapter on three boxes no longer has its lower bound 2/(n(n-1)), because the new Section 7 proves the larger and exact value 2/(n(n-2)). Nothing released was false.

## v0.82.0

One new chapter:

- How Often Observers of Independent Classical Sources Can Agree without Communication: The Best Chance for Every Law of the Common Output, up to a Constant Factor.

No released statement or number has changed.

## v0.81.0

One new chapter:

- Sum-Zero Quadratic Forms with One Positive Square: Light Cones, Games, and Dirichlet Laws.

Extended:

- Multi-Copy Amplification, Generalized Lovász Bounds, and Regularized Schrijver Numbers. The bound for the four-state kernel has the exact value (799 - 138 sqrt 10)/106, and no finite power of the kernel attains it. A remark explains, by a theorem of Strassen in the form of Zuiddam, that the asymptotic rate is a minimum over a family of functionals.

No released statement or number has changed.

## v0.80.1

The recorded output of the check in the chapter Commuting Laws and the Flags of a Projective Plane is now the file check.txt.

No released statement or number has changed.

## v0.80.0

Two new chapters:

- Finite Labelled Trees Decide Which Laws of the Share of a Set Are the Same for All Populations, if Sample Points and One Shared Coin Choose the Set.
- Commuting Laws and the Flags of a Projective Plane.

References to the new chapter on finite labelled trees added in:

- Uniform Laws on Convex Bodies, Projected to a Line, Are Distribution-Free Coverage Laws for Rules with One Shared Coin.
- Half of an Unknown Population from a Sample and One Shared Coin: The Least Mean Square Error if the Law of the Share Is the Same for Every Population.

No released statement or number has changed.

## v0.79.0

One new chapter:

- Any d-1 Observers Can See Only Coin Tosses While All d See the Arrow of Time.

Cross-references to related chapters and short remarks added in:

- With a Free Sample Size, Ranks Alone Give Every Universal Law of the Shares of Finitely Many Blocks.
- Half of an Unknown Population from a Sample and One Shared Coin: The Least Mean Square Error if the Law of the Share Is the Same for Every Population.
- The Best Exponential Rate for Turning One Coin or Die into Another, for All Biases at Once.
- Driven Markov Chains That Hide the Arrow of Time from Every Yes/No Question.

No released statement or number has changed.

## v0.77.0

Three new chapters:

- With a Free Sample Size, Ranks Alone Give Every Universal Law of the Shares of Finitely Many Blocks.
- The Best Exponential Rate for Turning One Coin or Die into Another, for All Biases at Once.
- Half of an Unknown Population from a Sample and One Shared Coin: The Least Mean Square Error if the Law of the Share Is the Same for Every Population.

Credits added in the chapter on von Neumann's serial correlation ratio, and pointers in the chapter on shared coins.

No released statement or number has changed.

## v0.76.0

Credits to earlier work brought up to date in:

- Uniform Laws on Convex Bodies, Projected to a Line, Are Distribution-Free Coverage Laws for Rules with One Shared Coin.

No released statement or number has changed.

## v0.75.0

Two new chapters:

- A Small Defect Can Have a Fixed Price: Making a Nearly Exact Reduction of a Markov Chain Exact and Reversible.
- Driven Markov Chains That Hide the Arrow of Time from Every Yes/No Question.

References to the new chapters added in:

- What a Nearly Exact Reduction of a Markov Chain Preserves. The price for three blocks, which its limits had called open, is determined in the new chapter.
- Three Boxes and the Arrow of Time.

No released statement or number has changed.

## v0.73.0

Extended:

- What a Nearly Exact Reduction of a Markov Chain Preserves. New Proposition 6.5: a sharper upper bound for the price of reversible rounding with three or more blocks. No released statement or number has changed.

## v0.72.0

A reference to another chapter added in:

- What a Nearly Exact Reduction of a Markov Chain Preserves.

## v0.71.0

One new chapter.

- When Independent Fair Coins Choose Your Friends: Uniform Friend Counts Force a Family Tree.

## v0.70.0

One new chapter.

- What a Nearly Exact Reduction of a Markov Chain Preserves.

Extended:

- A Tournament at Every Vertex: Random Matchings from Exponential Scores. New Proposition 6.2: the formula for edge covers cannot be made smaller. No released statement or number has changed.

References to other chapters added in:

- Three Boxes and the Arrow of Time.

## v0.69.0

One new chapter.

- What It Costs to Merge Two States of a Driven Markov Chain.

## v0.68.0

One new chapter.

- Uniform Laws on Convex Bodies, Projected to a Line, Are Distribution-Free Coverage Laws for Rules with One Shared Coin.

## v0.67.0

One new chapter.

- A Tournament at Every Vertex: Random Matchings from Exponential Scores.

## v0.63.0

Two new chapters.

- How Many Causes Does a Failure Have? Critical Percolation and the Threshold at Order log L.
- Three Boxes and the Arrow of Time.

## v0.60.0

The working notes now have one PDF for each part. The numbers of chapters, sections, theorems and equations are unchanged. Tables and figures are numbered within each part.

## v0.24.0
- Added five chapters to Part B (B7 to B11):
  - `multicopy-amplification-lovasz-bound` (B7)
  - `walk-orders-all-dimensions` (B8)
  - `b-function-poles-spread-and-castling-power` (B9)
  - `phase-space-count-mixture-compression` (B10)
  - `streaming-compilation-mixture-likelihoods` (B11)

## v0.22.0
- Added Part B (Probability, Geometry, and Computation) with six chapters (B1 to B6).
