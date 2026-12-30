# Positivity and Hidden Structure: changes

## v0.180.0

D59. Exact B-PEP Comb Records, Prefix-Sharing Deterministic-Horizon Schedules, and the Continuum-Spine Obstruction: upgrades every deterministic-horizon or Markov-conditioned B-PEP tree automatically to simultaneous O(T^(-p)) objective-gap and squared-gradient-norm bounds; proves a sharp concave-cost obstruction ruling out infinitesimal-block continuum-spine combs for every p > 1; certifies by zero-float exact rational nullspace LDL^T factorizations five Markov-conditioned comb schedules pushing the certified rate from 13/10 = 1.300 to 6501/5000 = 1.3002 (6 blocks), 163/125 = 1.304 (8 blocks), 327/250 = 1.308 (12 blocks), 2617/2000 = 1.3085 (14 blocks), and 818/625 = 1.3088 (14 blocks, restarted strongly convex complexity O(kappa^(625/818)(1 + log_+(...)))); and certifies a 9-node prefix-sharing 4-block deterministic-horizon comb (zero rejection sampling) at 321/250 = 1.284 and 257/200 = 1.285 (C_obj < 1.306, C_grad < 2.611).

## v0.176.0

- D58 adds the Narayana schedule and lower bounds for independent blocks and independent steps.

## v0.173.0

D58. Unequal-Weight Randomized s-Composition, Pell-Lucas Gradient Descent, and I.I.D. Yao Lower Bounds: for randomized predetermined gradient descent on L-smooth convex functions with a minimizer, proves a sharp k=2 impossibility theorem and equality characterization for harmonic randomized s-composability of two deterministic exact s-composable blocks alongside a k-way quadratic moment obstruction; generalizes Grimmer, Shu, and Wang's 3-way binary randomized s-composition to arbitrary positive block weights and instantiates it as a strictly deterministic-horizon Pell-Lucas schedule (three blocks, one coin flip per composition) achieving simultaneous objective-gap and gradient-norm exponent log(387/125)/log(1+sqrt(2)) = 1.28221559... > 32/25 = 1.280; and exhibits a two-point Yao distribution on 1D smooth convex functions showing that every i.i.d. randomized stepsize law (even signed) incurs expected normalized suboptimality at least 7/(256 N).

## v0.168.0

D57. Isotypic Decomposition of Centered Kernel Alignment, Orthocentric Null Cones, and Antipodal Catastrophes: for n >= 4 samples, decomposes biased linear CKA via the S_n-isotypic splitting of doubly centered symmetric matrices into a permutation baseline, centered squared-norm Pearson correlation, and Song et al.'s unbiased CKA; analyzes the (0, alpha, 1) Pareto family of S_n-unbiased estimators and sharp PSD energy bounds; derives the exact S_n-null third moment and universal non-negative self-skewness on the U-centered subspace Z_n; classifies the Euclidean orthocentric-simplex null cone while refuting Szekely and Rizzo's (2014, arXiv:1310.2926v3, p. 5) zero-distance remark via the Descartes-Soddy-Gosset tangent-sphere inequality; and proves sharp quantitative instability, dual antipodal (-1) catastrophes attaining every value in [-1, 1] under identical strict pairwise distance ordering, and a spherical monotone positivity barrier paired with a general-n tie-free negative calibrated-CKA family.

## v0.167.0

D56. Conic Realizability of Centered Kernel Alignment and the Odd-Cycle Horn Hierarchy: characterizes m-by-m correlation matrices realizable on n samples by biased CKA via CS_+^m with real cpsd-rank at most n - 1, by commuting centered Gram matrices via CP_m with cp-rank at most n - 1, and by Song et al.'s unbiased CKA (n >= 4) via the rank-bounded elliptope of rank at most n(n - 3)/2; deduces non-realizable limits of finite-sample CKA matrices for large m; proves Z_m cosine Fourier self-duality of circulant CS_+^m matrices; gives a four-line block-matrix sum-of-squares proof of the Horn inequality on C_5-supported CS_+^5 matrices with sharp sample-size (n_min = 3) and noise thresholds; and determines the exact odd-cycle DNN_{2k+1} ceiling m(2 cos(pi/m) - 1) and asymptotic relative position 3/4 of the regular m-gon witness.

## v0.160.0

D55. For all sufficiently large d, every nonempty finite simple d-regular graph admits a proper edge colouring with each edge uniform on d² colours from independent uniform d-state vertex sources, attaining the minimum number of states at every vertex.

## v0.158.0

D43 credits Kellerer’s signed extension, corrects the references to Gladkov, Kolesnikov and Zimin,
distinguishes two Fourier degree bounds, and identifies the numerical bound tabulated for pairs.

D45 compares its sharp exponent with the bounds from Kellerer’s formula and from estimating each
contribution separately, and credits the zero-pattern argument behind the bound on row supports.

D46 credits Kellerer for the signed extension, Matúš for its minimum Euclidean norm under uniform
auxiliary laws, Oas and coauthors for the four-coin weights and Ghorai, Pan and Mahato for the Bell
expression and bound behind the finite equality cases, clarifies the comparison of maxima for two
triangles and rounds the forgotten-label certificate outwards.

## v0.154.0

D2 distinguishes the fixed-state and uniform-mixture laws, states the dimension in the six-observation
criterion, gives the local form of the general conditioning argument, and specifies finite-dimensional
convergence of the stationary valley labels.

D4 clarifies the domain of the permutation results, the minimum over matrices and entries, the ovoid and
bipartite Dicke criteria and the proof of the extreme-ray counts, and updates the credits for the order-four
threshold, finite cyclic groups and complete positivity on Euclidean space.

D13 specifies the signs in the hexad formula, the graph requirement in the six-pattern maximum and the
starts for the limiting walk, and defines conditioning on the two quadrics by the normalized surface
density. It also corrects the reference for the exact value of Watson’s integral.

D15. We specify independent uniform wall points, include parallel walls in the polytope criterion, clarify
positive critical densities, zero priorities and shared vertex sources, and credit Ma and Li for the
unweighted classification behind three of the four extra diagrams.

D18 credits Dykema and Strawn for block divisibility and Gottlieb for the rank underlying the all-partitions
example, specifies the pattern signs and transverse Hessian condition, and distinguishes relative phase
diffusion from convergence of valley labels at finitely many times.

D32 restricts factor preservation to forward time, specifies the logarithmic Hamiltonians and circular order
for the dual response formula, clarifies the domains of the complex curve and the variational problem, and
corrects the description of the moduli space of six ordered points and the credits for diagonal completions
and the action on principal minors.

D34 clarifies the boundary order and the two readings of the flow, specifies forward time and the interval
before an exit, distinguishes the four-replica argument from its small-field consequence, and credits Shmalo
for the four-terminal inequality.

D39 distinguishes directed conductances from jump rates, specifies the observation laws and entropy costs,
and clarifies the shear model and approximation argument.

D41. We specify at least two sites and positive boundary rates, clarify conditioning on prescribed
occupations and the range of the negative association argument, and identify the zero-backward-rate cases
that follow from earlier formulas and methods. We credit Xu's coefficient result for lattice path matroids
and give a source for the four functions inequality.

D49 normalizes the clique orbit average, distinguishes a double root from a separate positive interval,
extends the complete positivity bound for (25,9,3) through 7/25 and clarifies the endpoint bounds.

D51 specifies the jet order at infinity, parallel edges in gluing and the boundary span at zero, and
distinguishes ranks from representation counts.

D52 specifies the grid degree bound and direction of translation, identifies the marked covariance and the
centered boundary-pair Walsh matrix, and corrects the descriptions and checks of finite examples.

D53 specifies the family of inputs, the unit-mean condition and the spin-factor dimension. It corrects the
Lorentz normalization, contraction endpoint and stability operator and distinguishes joint nonlinearity from
separate affinity.

## v0.153.0

D7 requires at least one edge and specifies positive edge probabilities for the strict gap.

## v0.152.0

D12 specifies the complete graph in its title. D47 clarifies the sign-wave argument and the
dimension in the comparison bound. D48 distinguishes the signed design from its representatives
and excludes repeated lines. D49 corrects the sign of the copositive obstruction and the range
of the prime bound. D50 specifies when a representation attains equality and credits the local
diagonal identity. D51 corrects the domains of the Potts identities and the covariance and gluing hypotheses.

D52 corrects the full-rank example. Its stars share terminals. Joining components by edges of
zero coupling extends the tree bound to every forest. We also repair the planar boundary induction
and transfer formulas. D53 specifies the isotropic rate and the scope of the reweighting result.
D54 states the coupling restrictions on the six-spin example.

## v0.151.0

D43 distinguishes signed extension from the contextual fraction and corrects the support scale. The comparison with a random assignment in the corollary on pairs uses q = o(n/log n) and the stated lower bound.

## v0.110.0

One new chapter:

- Six-Spin Partial Correlations in Zero-Field Ising Models: A Negative Coupling in the Conditioning Set, Cubic Residuals, and a Case with Mixed Signs: shows that one negative coupling among the four conditioning spins can make the partial correlation of two of six spins negative, on a seven-edge graph and for all strengths of the couplings, which answers Open Problem 2 of Shmalo's five-spin preprint, while for nonnegative couplings the sign is Shmalo's six-spin theorem; gives a closed form for the covariance matrix of the four cubic residuals of an even law on four spins, with the signs of its entries for all pairwise laws, for even laws that are totally positive of order two, and for nonnegative pair couplings with a nonpositive four-body coupling; characterizes when the effective four-body coupling of four spins of a ferromagnet is strictly negative; and proves a pointwise inequality for cubic coefficients, which gives a nonnegative partial correlation for six spins with couplings of any signs inside a set of three.

Changed:

- Planar Ferromagnetic Ising Models Without Field Are Planar Resistor Networks: the later theorem of Shmalo on six spins is cited beside the one on five.

No released statement or number has changed.

## v0.109.2

Changed:

- Compatible Pair Laws on a Cycle of n Finite Variables Have a Signed Joint Law with Negative Mass at Most 1/(n-2): credits added to Kellerer for the existence of a signed joint law, and to Oas, Acacio de Barros and Carvalhaes and to de Barros, Dzhafarov, Kujala and Oas for the cases of three and four variables.

No released statement or number has changed.

## v0.100.0

One new chapter:

- Exact Quasi-Stationarity on Symmetric Cones, Lorentz Cones, and Multivariate Real-Stable and Hyperbolic Polynomials.

No released statement or number has changed.

## v0.99.0

Correction in the chapter on Paley distance kernels: the hexagon was missing from the list of connected Taylor graphs with positive semidefinite kernels on [0,1], which has six graphs and not five.

Correction in the chapter on Potts rigidity: the ranks of the planar connection matrices at q = 2 and q = 3 follow from known results on the Temperley-Lieb algebra, for every number of terminals; the chapter had called the case q = 3 open from eight terminals on.

Credits added in the chapters on spheres, on the Lovász number of triangle-free graphs, and on the interface rank of Ising separators.

Two released statements have changed, those of the first two paragraphs.

## v0.98.0

Two new chapters:

- Series-Parallel Potts Rigidity and Minimal Compositional Enrichments for Multi-Terminal Gluing.
- Odd-Walsh Interface Dimension in Zero-Field Ising Models: Planar Full Rank, Hub-Separated Wheels, and Outer-Face Compression.

No released statement or number has changed.

## v0.97.1

In the chapter on the real symmetric Grothendieck constant: credit to Hirschfeld for the trigonometric approximation of the cut polytope. In the chapter on all k-subsets: a footnote on sources corrected.

No released statement or number has changed.

## v0.97.0

Three new chapters:

- No Ghosts for Spheres: Tight Complex Waring Decompositions of Powers of Quadratic Forms.
- Sharp Trace Bounds and Strongly Regular Extremals for the Lovász Number of Triangle-Free Graphs.
- Paley, Conference, and Symmetric-Design Distance Kernels.

Extended:

- Gluing the Laws of All k-Subsets of n Variables Costs, at Worst, Negative Mass of Order n to the Power k-1 for Fixed k ≥ 2. New section "Between few letters and many": exact uniform-marginal reduction, explicit (qn)^((k-1)/2) upper bounds for 2 <= q <= n, the complete uniform order of N_q(n,2) for all n >= 3 and q >= 2 (removing the sqrt(ln q) gap and yielding N_n(n,2) = Theta(n ln ln n / ln n)), modular-sum lower bounds, permutation 2-CSP corollaries, and support-q obstruction plus determinant (k-1)-consistent families for k >= 3.

No released statement or number has changed.

## v0.96.0

One new chapter:

- The Real Symmetric Grothendieck Constant Is π - 1 and the Negative Mass Price of Semidefinite Pair Data Is π/2 - 1.

No released statement or number has changed.

## v0.93.0

One new chapter:

- Combining Gluing Problems: Prices Multiply for Independent Data, and Correlated Data Can Cost More.

No released statement or number has changed.

## v0.92.0

One new chapter:

- Gluing m Compatible Laws of at Most k ≥ 2 Variables Each Costs Negative Mass at Most a Constant for k Times m to the Power 1-1/k.

Extended:

- Gluing All but One of n Bits Costs, at Worst, Negative Mass of Order the Square Root of n. The least negative mass of a given family from two sorted lists; for odd n, the evenly split family is the only worst case up to exchanging 0 and 1 in some of the bits; and a new Section 6 on the pair laws of three variables with more letters: the least negative mass is always given by a set of strings if one variable is a bit or all three have three letters (computer-assisted), but not always for at least 3, 4 and 4 letters.

Pointers to the new chapter added in the chapters on pair laws and on all k-subsets.

No released statement or number has changed.

## v0.91.0

Extended:

- Gluing the Laws of All k-Subsets of n Variables Costs, at Worst, Negative Mass of Order n to the Power k-1 for Fixed k ≥ 2. Added the price for several parties with several settings each, the worst pair laws of n bits with bounds for the constant, and the exact values for three to nine bits, which a program checks. No earlier statement changes.

No released statement or number has changed.

## v0.89.0

One new chapter:

- Triangle-Constrained Copositive Bounds and Parrilo Separations on Rank-Three Strongly Regular Graphs.

Extended:

- Planar Ferromagnetic Ising Models Without Field Are Planar Resistor Networks. New Section 12 on gluing at a single hidden shared vertex (shifted precision matrices with the 1-d/2 correction and negative leaks), the impossibility of any local edge-by-edge matrix rule carrying both Ising parallel and series laws to addition and Schur complement, the uniqueness of q from the Potts parallel and series laws, and the rational additive effective-resistance metric on trees together with the exact n ≤ 3 versus n ≥ 4 threshold for positive row sums of the inverse correlation matrix. The conclusion is now Section 13; no released theorem changes its number or wording.

No released statement has changed. No released number has moved, except that the section on limits of the extended chapter is now Section 13.

## v0.88.0

One new chapter:

- Gluing the Laws of All k-Subsets of n Variables Costs, at Worst, Negative Mass of Order n to the Power k-1 for Fixed k ≥ 2.

Pointers to the new chapter added in:

- Gluing All but One of n Bits Costs, at Worst, Negative Mass of Order the Square Root of n.
- Compatible Pair Laws on a Cycle of n Finite Variables Have a Signed Joint Law with Negative Mass at Most 1/(n-2).

No released statement or number has changed.

## v0.87.0

Extended:

- Gluing All but One of n Bits Costs, at Worst, Negative Mass of Order the Square Root of n. New Section 5 on adding mass instead of subtracting it: if the marginals only have to be at least the prescribed laws, less than one extra unit of mass always suffices for bits, with the exact worst case for odd n and a bound for larger alphabets; for all compatible laws of n-1 among n bits the least extra mass equals the least negative mass exactly when n is at most 4; and the largest quotient of the two grows like the square root of πn/8.

No released statement has changed. No released number has moved, except the section on limits of the chapter on n bits, now Section 6.

## v0.84.0

One new chapter:

- Gluing All but One of n Bits Costs, at Worst, Negative Mass of Order the Square Root of n.

A pointer to the new chapter added in:

- Compatible Pair Laws on a Cycle of n Finite Variables Have a Signed Joint Law with Negative Mass at Most 1/(n-2).

No released statement or number has changed.

## v0.83.0

Extended:

- Compatible Pair Laws on a Cycle of n Finite Variables Have a Signed Joint Law with Negative Mass at Most 1/(n-2). A theorem on triangles, with sharp constants: the least negative mass is bounded by the distance of one pair law from the one that the two others give through a Markov chain. A credit to Sun for two partitions.

No released statement or number has changed.

## v0.81.0

Extended:

- Three Density Thresholds for Random Matchings of a Finite Connected Graph: Independence, Covers, Sources. A remark on hypergraphs: the criterion for random matchings from independent sources when any two edges share at most one vertex, an example where it fails for larger overlaps, and a short proof, from the triangle, of a theorem of He, Li, Liu, Wang and Xia.

No released statement or number has changed.

## v0.65.0

Credits and remarks on sources corrected or added in:

- All Correlations Have One Sign in the Steady State of the Asymmetric Exclusion Process with Entry at One End and Exit at the Other.

## v0.63.0

One new chapter.

- All Correlations Have One Sign in the Steady State of the Asymmetric Exclusion Process with Entry at One End and Exit at the Other.

## v0.62.0

Three new chapters, one chapter extended.

- Markov Blankets of Repulsive Binary Variables Split into Two Independent Parts.
- At Weak Noise, the Junctions of Flat Valleys Show Circulation without Net Flux Only as Speed.
- Every Nondegenerate Stable Linear Diffusion Has Linear Coordinates Half of Which Are Mutually Separated.
- Extended: Chapter D37, on compatible pair laws and negative mass, has four new sections. They give the exact least negative mass of every box on a cycle and the exact value for few letters, the price 1 + 1/n of the wheel with n ≥ 3 spokes (4/3 for the complete graph on four vertices), a lower bound for every graph with a triangle, better lower bounds for complete graphs and for K_{3,3}, the 2-trees of price 1, and the supremum 3/2 over 2-trees. For two letters the values on a cycle follow from work of Das, Kundu and Sarkar and of Araújo, Quintino, Budroni, Terra Cunha and Cabello. Theorem D37.2.3, quoted before from Kharoof, Ipek and Okay, is now stated for alphabets of any finite sizes, with a description by circulations, and proved. The classification is theirs. No listed released statement changed. Sentences after D37.2.4, D37.4.5, D37.4.6, D37.5.3 and D37.5.4 point to the new results.

## v0.60.0

The working notes now have one PDF for each part. The numbers of chapters, sections, theorems and equations are unchanged. Tables and figures are numbered within each part.

## v0.59.0

Three new chapters.

- Every Quasi-State Is Linear on Hereditarily Indecomposable Continua of Any Dimension.
- Two-Party No-Signalling Boxes with S Settings a Side Violate Bell Inequalities by at Most a Factor S, for Any Number of Outcomes.
- Compatible Pair Laws on a Cycle of n Finite Variables Have a Signed Joint Law with Negative Mass at Most 1/(n-2).

## v0.58.0

One chapter has two new sections.

- Planar Ferromagnetic Ising Models Without Field Are Planar Resistor Networks (chapter ising-models-are-resistor-networks): new Section 10 on spins that are unit vectors in N dimensions: with at least six terminals in a fixed cyclic order, their boundary matrices on plane graphs are those of planar Ising models only for N = 1 and in the limit N = ∞. New Section 11 on gluing two ferromagnets at observed spins: the resistor networks add if no cycle runs through both pieces, fail to add at almost all couplings otherwise, and at all couplings for two shared spins and in most cases for three. The conclusion is now Section 12; no released theorem changes its number or wording.

## v0.57.0

Eight chapters have new sections. No released theorem changes its number or wording.

- Chapter graph-distances-hyperbolic-gap: new Section 8 on arbitrary metric spaces: if an exponential of the distance is of hyperbolic type, the space is strongly hyperbolic with the same parameter, and for integer distances the critical base is infinite or less than 4. The conclusion is now Section 9; no released number moves.
- Chapter ten-oscillators-six-normal-readings: new Section 6 drops the condition of general position from the theorem on the largest number of null lines: exactly one more model appears in each of the two cases. The conclusion is now Section 7; no released number moves.
- Chapter distance-kernels-wishart-set: new Section 7 on strongly regular graphs without triangles: a gap in the values for which the distance kernel is completely positive, and a graph on 77 vertices where complete positivity is lost and comes back. The limits are now Section 8; no released number moves.
- Chapter perfect-groups-and-dowling-lattices: new Section 5 on random flats of other geometric lattices, among them affine planes, where the allowed parameters contain an interval, supersolvable lattices and uniform matroids. The conclusion is now Section 6; no released number moves.
- Chapter three-thresholds-random-matching: new Section 8 on the matrices of powers of the distance for cones over bipartite graphs, for graphs changed by twists, and for 2-trees. The conclusion is now Section 9; no released theorem changes its number or wording.
- Chapter walls-of-a-simplex-random-matchings: one paragraph on the loss of fairness as a weighted sum of relative entropies. No number moves.
- Chapter magnitude-of-finite-sets-in-groups: new Section 4 on universal covers of finite graphs, and new Sections 5 and 6 on weights that are not symmetric, with total mass below two and equal to two. The conclusion is now Section 7; no released theorem changes its number or wording.
- Chapter discrete-balance-model-two-factions: new Section 7 on functions of the correlations that every round keeps. The conclusion is now Section 8; no released theorem changes its number or wording.

## v0.56.0

Chapter balance-flow-integrable-up-to-four, on the social-balance flow of five or more people: the case n = 6 is completed. The alternating sum of the six pentads is a polynomial first integral that generates the flow, and with the nine dual conductances it forms a complete commuting set on an open dense subset of the connected nonnegative states. No released number moves.

## v0.55.0

One new chapter.

- Planar Ferromagnetic Ising Models Without Field Along the Balance Flow: At Most One Visit, or Consensus.

It names the sources we have not yet read.

## v0.54.0

One new chapter.

- When Correlations Become the Next Interactions: Two Factions from Almost Every Start up to Temperature One.

It names the fields that were searched only briefly for earlier work.

Chapter ising-models-are-resistor-networks: new Sections 8 and 9, Remark 3.6 and Corollary 4.6, on homeomorphisms that respect duality, forgetting spins, and ferromagnets on any graph. The sentence on homeomorphisms that preserve the cells and also duality or critical models is updated: it now speaks of four or more terminals only. The conclusion is now Section 10; no released theorem changes its number or wording.

## v0.53.0

Chapter balance-flow-planar-networks: new Section 10 on friendships that are not mutual, with the limit from every nonnegative strongly connected start, and with planar networks whose edges have a weight for each direction, which stay planar and whose circular minors never decrease; planar networks also stay planar under noise in the personal rates; credits to three earlier papers of the author and to Fairlie and Ueno for the form of the flow and the case of four people. No earlier statement has changed. The released numbers of theorems and equations are unchanged; the conclusion is now Section 11.

Chapter total-positivity-only-ising: the case q > 2 now rests on one explicit choice of the odds and a determinant that can be checked by hand from its nine entries. No statement has changed.

Chapter twelve-groups-lovasz-theta: one sentence on the Shannon capacity.

## v0.52.0

Two new chapters.

- The Least Magnitude per Point in a Group Detects Amenability for Small q, with Exact Values on Regular Trees.
- No Complete Set of Meromorphic Integrals for the Social-Balance Flow of Five or More People.

They name the sources we have not yet read.

Chapter positive-below-the-growth-rate: on finite complete multipartite graphs and for 0 < q < 1 the matrix of q^distance is completely positive exactly if it is positive semidefinite, and at the threshold of K(m,n), with m and n at least 2 and not both 2, a random partition exists only for m = n; an upper bound for the thresholds of random lifts; a bound for infinite groups with property (T). No released number of a theorem or equation moved; the conclusion is now Section 10.

## v0.51.0

One new chapter.

- Vertex-Transitive Graphs Without Cut Vertex: Positive Critical Exponent Means Complete or an Odd Cycle.

It answers a question of Koolen, Abdullah, Gebremichel and Hayat on distance-regular graphs, and it names the sources we have not yet read. Chapter D26 points to it.

## v0.50.0

Chapter higher-rank-finite-index: the fixed subspace in the main theorem is now positive definite over every field treated, so a representation of finite index is trivial plus unitary. New consequences for functions, isometric actions, products, displacement and the whole group G(k), with examples for SL(2). The released numbers of theorems and equations are unchanged; the conclusion is now Section 9, and Subsection 3.3 is now 3.5.

## v0.49.0

One new chapter.

- Among Many Points, the Determinantal k-Subsets Closest to Uniform in Chi-Square Are the Projective 2-Designs.

It names the sources we have not yet read. The earlier chapters are unchanged.

## v0.48.0

Three new chapters, and a pointer in an earlier one.

- Large Cliques with Small Pieces: The Connected Graphs with Positive Critical Exponent.
- Positive up to One over the Growth Rate: Exponentials of Word Length and Graph Distance with a Small Base.
- Groups of Rank at Least Two and Forms with Finitely Many Plus Signs: Continuous Representations over Non-Archimedean Fields, and Powers of the Generic Norm.
- The chapter on graph distances of hyperbolic type says in three places that the first new chapter answers the question it leaves open.

Each new chapter names the sources we have not yet read. No earlier statement has changed.

## v0.47.0

Two new chapters.

- From Covering to Exact Rules: On d + k Points of the Circle, Nonnegative Weights of Degree k for Every Density of Degree at Most d – k Give Nonnegative Weights of Degree d.
- Parallel Connections Beat Crossing Ones by an Explicit Gap: Four Boundary Points in Planar Percolation. Two of its theorems are computer-assisted, and it says which.

Each names the sources we have not yet read. The earlier chapters are unchanged.

## v0.46.1

A repair of the files, with no change to the text. The record of the checks for the chapter on planar Ising models and resistor networks named two output files that were missing from the repository of v0.46.0. It now names the copies that are there, so that `make check` passes again.

## v0.46.0

Two new chapters, and a paragraph added to two earlier ones.

- Planar Ferromagnetic Ising Models Without Field Are Planar Resistor Networks: Inverting the Boundary Correlation Matrix.
- Unitarity Decided by One Neighbour: From Parabolic Subgroups to a Real Reflection Group, for Minimal Submodules over Rational Cherednik Algebras.
- The chapters on unitarity of the minimal submodule and on exponents and positive definite powers each have a new paragraph at the end of a section, which points to the second new chapter.

Each new chapter names the sources we have not yet read. No earlier statement has changed.

## v0.45.0

Two new chapters.

- Reflection Positivity for Continuous Functions of the Lattice Laplacian Is Operator Monotonicity.
- The Social-Balance Flow Keeps Planar Resistor Networks Planar, Never Lowers a Circular Minor and Conserves Dual Conductances.

Each has a footnote that names the sources we have not yet read. The earlier chapters are unchanged.

## v0.44.0

Two new chapters, and additions to three earlier ones.

- Oscillator Memories in Pieces: Hebb Networks of Orthogonal Patterns That Split, in Weak Noise.
- For Exactly Twelve Finite Groups, the Lovász Number of Every Cayley Graph Is Its Independence Number.
- The chapter on ten oscillators and six normal readings has a new proposition at the end of its section on the one bit: over all choices of signs of the ground states, one bit is the most that an ordered reading can reveal.
- The chapter on stored patterns and hexads now points to the new chapter for the noise on a hexad.
- The chapter on ten groups now credits Farrokhi and Mohammadian for connection sets in the table of excluded groups.

Each new chapter has a footnote that names the sources we have not yet read. No earlier statement has changed.

## v0.43.0

One new chapter, and an addition to an earlier one.

- Boundary Connections in Planar Random-Cluster Models Are Totally Nonnegative Only for the Ising Model. It has a footnote that names the sources we have not yet read.
- Critical Random Matchings from Independent Sources Are Views from the Walls of a Simplex: a new proposition at the end of the section on critical matchings. The critical densities are exactly the fair optima for positive edge priorities, and mutual choice along a random walk attains them.

No earlier statement has changed.

## v0.41.0

Two new chapters.

- Critical Random Matchings from Independent Sources Are Views from the Walls of a Simplex.
- Positivity on Wreath Products Detects Random Dowling Flats Unless the Base Group Is Perfect.

Each has a footnote that names the sources we have not yet read. The earlier chapters are unchanged.

## v0.40.0

One new chapter.

- Unitarity of the Minimal Submodule of Polynomials over Rational Cherednik Algebras of Real Reflection Groups.

It has a footnote that names the sources we have not yet read. The earlier chapters are unchanged.

## v0.39.0

One new chapter.

- Six Orthogonal Patterns in Twelve Oscillators: Ground States Form a Graph Except for Hexads.

It has a footnote that names the sources we have not yet read. The earlier chapters are unchanged.

## v0.38.0

Two new chapters.

- Strongly Rayleigh Measures on Four Points Are Determinantal over the Quaternions.
- Symmetric Vertex Sources Need an Affine Plane for d² Edge Colours, Others Often Do Not.

Each has a footnote that names the sources we have not yet read. The earlier chapters are unchanged.

## v0.37.0

Four new chapters.

- Three Density Thresholds for Random Matchings of a Finite Connected Graph: Independence, Covers, Sources.
- Uniform Colourings from Independent Edge Sources Need 2 to the Power d Colours on Finite d-Regular Graphs.
- Crossing Connections in Percolation: Two Disjoint Paths Are the Only Obstruction.
- Reflection Length and Positive Definite Functions: Exponents, a Half-Line and a Random Flat.

Each has a footnote that names the sources we have not yet read. The earlier chapters are unchanged.

## v0.36.0

Two new chapters.

- Groups on Which Every Left-Invariant Distance of Negative Type Is a Metric.
- Positive Real Three-by-Three Pencils and Quadratic Maps of the Two-Sphere Come from Triangles.

Each has a footnote that names the sources we have not yet read. The earlier chapters are unchanged.

## v0.35.0

Two new chapters.

- Distance Kernels on Grassmann and Related Graphs Are Positive Exactly at Wishart Degrees of Freedom.
- On Exactly Ten Groups, Every Nonnegative Positive Definite Function Is Completely Positive.

Each has a footnote that names the sources we have not yet read. The earlier chapters are unchanged.

## v0.34.0

A new part with two chapters.

- Hyperbolic Exponentials of Graph Distances: Every Base Works, or None Above One Plus Root Two.
- Six Readings of Ten Oscillators: A Normal Sample Conditioned on Zero Third Moment.

Each has a footnote that names the sources we have not yet read. The chapters of the other parts are unchanged.
