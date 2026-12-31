# Arithmetic Geometry and Representation Theory: changes

## v0.212.0

- Added Wild Local Conductor Laws, Multi-Term Convolution Kernels, and Symmetric-Power Analytic Ranks (sym-power-rank-factory): Unconditional all-degree local conductor laws for symmetric powers of elliptic curves over finite extensions of the p-adic numbers (covering potentially multiplicative reduction at all primes and wild ramification at 2 and 3), a multi-term nonnegative bandlimited convolution-kernel explicit formula yielding central-order upper bounds and lowest non-central zero-height lower bounds, and 34 certified 40-digit interval-arithmetic enclosures for 14 rational elliptic curves including 24 exact central analytic ranks and zero-height bounds, conditional on the pinned Lean 4 development constantterm/gln (commit 2e2c0bfdd88ec0fd0bc137d3b503558aeb2d7474).

## v0.211.0

- Added Alternating Cohomology, Polynomial Möbius Sums, and Tate-Pole Bounds on the Seven-Observation Skewness Fourfold (x7-skewness-fourfold): proves good reduction for all p ≥ 11 and computes all S_7-alternating Betti and Hodge numbers of the central seven-observation sample-skewness fourfold, its boundary threefold, and its quotient diagonal cubic fourfold Y_4, establishing exact polynomial Möbius-sum formulas for p ≥ 11 (with the weight-3 CM newform g_35 for ℚ(√−35) and Mazur p-divisibility), an exact mod-2 parity law for all odd p ≥ 3 and c ≠ 0, and conditional Hasse–Weil, GRH, and Tate-pole prime-averaged asymptotics under pinned constantterm/gln (commit 2e2c0bfdd88ec0fd0bc137d3b503558aeb2d7474).
- Added Odd-Convolution Tate-Pole Bounds, Sunset K3 Picard Ranks, and Five-Edge Calabi–Yau Analytic Ranks (sunset-picard-and-analytic-ranks): proves permutohedral boundary vanishing, O(q) Chebyshev–Kloosterman trace formulas, exact non-alternating Galois decompositions, F_2/F_3 smoothness, and exact tame conductors for equal-mass 4- and 5-edge sunset varieties, then introduces an odd-convolution Weil–Mestre Tate-pole bound to certify exact Picard ranks ρ(X_{5,ℚ}) = ρ(X_{11,ℚ}) = ρ(X_{-1,K}) = 16 (K ∈ {ℚ(√−3), ℚ(√−4), ℚ(√−8)}) plus a calibration check at s = 1, and conductor-parametrized analytic-rank bounds for three 5-edge sunset Calabi–Yau threefolds (under W_s^{I_2} = 0 and a_5(W_5) ≤ 3), conditional on pinned constantterm/gln (commit 2e2c0bfdd88ec0fd0bc137d3b503558aeb2d7474).

## v0.210.0

- Added Polynomial Möbius Sums and Sample Skewness-Kurtosis Varieties (mobius-skewness-kurtosis): equates (−1)ⁿ times the polynomial Möbius sum in any separated finite-type family of monic degree-n polynomials (n ≥ 2) over a finite field of odd characteristic to S_n-alternating Frobenius traces, yielding an all-degree two-coefficient law (odd p not dividing n), exact weight-3 CM newform and elliptic-curve formulas for n = 5, 6 sample skewness and n = 5 kurtosis at y = 5/2 (p ≥ 7, including a singular K3 surface of CM discriminant −15), an exact parity dichotomy for n = 6 kurtosis (p ≥ 5), and conditional prime-averaged square-root asymptotics under external Hasse–Weil, GRH, and Tate-pole inputs.
- Added Hyperoctahedral Projectors, Wild 2-Adic Conductors, and Symmetric-Power Analytic Ranks (sym-power-analytic-ranks): verifies Scholl's hyperoctahedral determinant projector isolating Symⁿ H¹(E) inside Hⁿ(Eⁿ) and gives a case-free proof of the wild 2-adic conductor formula a₂(Sym²ᵏ⁻¹ E) = k f₂(E) for additive potentially good wildly ramified elliptic curves over ℚ₂ (v₂(j) ≥ 0, f₂ ≥ 3), then deduces certified 40-digit interval-arithmetic Weil–Mestre analytic-rank bounds for Sym³ and Sym⁵ of six rational elliptic curves (39a4, 312, 2793, 105, 37a1, 176c2) together with a dimension-zero Dedekind-zeta ERH unification check, conditional on pinned constantterm/gln (commit 2e2c0bfdd88ec0fd0bc137d3b503558aeb2d7474).

## v0.208.0

- Updated One-Bit Recovery of Zeros and Prime-Square Poles from One Block. Under the prime number theorem alone, Section 8 establishes the sharp (1+o(1)) phase diagram of the confidence functional D_*(u) from the moving left cut through the central sqrt(T) Gaussian window, the unified tilted moderate- and large-deviation regime, the exact Gaussian CDF crossover at tilt parameter theta = 1/2, and early asymptotic saturation. Delayed unbiased block rounding replaces the pathwise feedback floor by a capped l^1-l^2 block-variation functional D_h(v), raising the unconditional feedback exponent from lambda(1/2) ≈ 0.6849 to lambda(59/80) ≈ 1.0084 > 1 via the prime-gap theorem of Baker, Harman, and Pintz, and establishing a saturation matching ceiling M ≤ c_H T^(-2) e^(3T) invariant across symmetric kernels satisfying the stated regularity and envelope-scaling hypotheses.

## v0.207.0

- Updated One-Bit Recovery of Zeros and Prime-Square Poles from One Block. For arbitrary unbounded complex streams satisfying a weighted L^q moment bound (q > 2) on the block, a private-coin one-bit-per-prime encoder using a doubly-exponential floating-point outlier grid recovers the first profile uniformly in O(log log T) persistent bits at polynomial confidence and polylogarithmic accuracy. For unitary cuspidal GL_2 over Q under the stated local and adjoint hypotheses without Ramanujan, first traces alone recover exact fixed-height zero orders and detect norm shifts in the doubled band in O(log log T) persistent bits at polynomial confidence. An Orlicz L^2 (log L)^alpha boundary gives subpolynomial persistent bits for pointwise growth exponent theta < 1/2, while uniform block-sampling outlier schemes incur Omega(1) error at theta = 1/2 in pure L^2.

## v0.189.0

- Updated One-Bit Recovery of Zeros and Prime-Square Poles from One Block. For arbitrary bounded first traces the chapter bounds uniform profile error in terms of encoder states and failure probability. Under the bounded joint hypotheses it recovers exact zero orders with O(log log T) persistent bits at block scale T and polynomially small failure probability.

## v0.188.0

- Recognizing Infinite Families of Isogenous Integer Specializations (isogenous-integer-specializations) decides whether, for a nonconstant rational function over ℚ, infinitely many pairs of distinct integers away from its poles give geometrically isogenous elliptic curves with the specified j-invariants.

## v0.186.0

- Updated Signed Speed from One Epoch. Under the prime number theorem, for one hidden cutoff above a fixed sufficiently large floor and small positive bounded measurement noise, the adaptive query order for signed relative error at most one quarter now covers every private fair bit budget and every failure probability in (0, 1/10]. At failure 1/10 deterministic adaptation alone has the same query order as a prescribed list.

## v0.184.0

- Added Signed Speed from One Epoch, including sharp bandwidth bounds, relative accuracy from two exact prime averages and adaptive randomized search with matching worst-case query orders at positive noise.

## v0.183.0

Equal Radicals of Primitive Triples (equal-radicals-of-primitive-triples) improves the bound on ordered pairs of distinct primitive positive sums a + b = c ≤ X, up to interchange of summands, with the same prime divisors of abc outside a fixed finite set E, from O(X^(8/5+ε)) to O(X^(88/57+ε)) for every positive ε, with the constants depending on E and ε.

## v0.182.0

- Updated “A Shared Threshold for Hecke Eigenvalues in Short Prime Intervals”. For two unitary cuspidal GL₂ forms over a number field with distinct cuspidal adjoints and cuspidal normalized fourth lifts, the specified shared random cut on squared Hecke magnitudes gives lower limiting mean disagreement at least 6/25 overall and 3/25 in each direction. The bounds and the coincident-fourth limits now hold in every narrow ray class for a nonzero integral ideal of polylogarithmic norm, cumulatively and on logarithmically short prime intervals.

## v0.181.0

- Added Labelled Character Probes for Reciprocal Spectra. For a known real coefficient field the chapter gives the exact partition criterion and separates exact identification from uniform continuity. It bounds the precision needed for rational coefficients with a common denominator and constructs two characters covering any finite prime range for fields of bounded degree.

## v0.179.0

A Real Obstruction for the Sunset Pair (sunset-chamber) rules out a real mixed Hodge section of the top torus quotient for at least three positive masses and every complex squared momentum outside zero and the squared signed mass sums.

## v0.177.0

Equal Radicals of Primitive Triples (equal-radicals-of-primitive-triples) bounds the number of ordered pairs of distinct primitive positive sums up to interchange, each of height at most X, with the same prime divisors of their products outside a fixed finite set E, by O(X^(8/5+ε)) for every positive ε, with the constant depending on E and ε.

## v0.175.0

Added “One-Bit Recovery of Zeros and Prime-Square Poles from One Block”. For bounded power traces under local continuation and pole hypotheses, one bit per ordered prime encoding the first two traces in one sufficiently late block recovers fixed-height zero multiplicities and locates both spectra even under cancellation. For Euler products under these local hypotheses with reciprocal unit-circle roots and known determinants, degree four is minimal for identical first traces at all primes and different central orders. For unitary cuspidal GL₂ over ℚ with cuspidal adjoint and the stated local and standard rectangle hypotheses, one bit per retained prime from first traces alone in one sufficiently late block recovers fixed-height zeros with exact orders and detects a pure norm determinant in the doubled band without Ramanujan.

## v0.174.0

Prime Supports of Rational Parameters (prime-supports-of-rational-parameters) bounds collisions between reduced nonzero fractions with matching prime supports of their coordinate products and, separately, of the nonzero values of a fixed integral binary form of positive degree nonvanishing on both axes, apart from scalings and scaled reciprocals preserving the set of distinct roots.

## v0.172.0

Added “A Shared Threshold for Hecke Eigenvalues in Short Prime Intervals”. For two unitary cuspidal GL₂ forms over a number field with distinct cuspidal adjoints and cuspidal normalized fourth lifts, the specified shared random cut on squared Hecke magnitudes gives lower limiting mean disagreement of at least 191/810 overall and 71/648 in each direction on logarithmically short prime intervals. For such pairs with coincident fourth lifts, the fixed cut at one gives limiting disagreement 2/5.

## v0.171.0

Isogenies in the Equal-Mass Sunrise Family (isogenies-in-the-sunrise-family) classifies all 27 unordered pairs of distinct integers outside 0, 1 and 9 whose sunrise cubics are isogenous over the complex numbers.

## v0.170.0

Uncut Sunset Periods (uncut-sunset-periods) proves real nonsplitting for five positive masses at sufficiently large parameter modulus and, for masses 1, 2, 4, 8, 16 under joint pure transport and mixed comparison for each finite subset and every finite coefficient augmentation in the mixed hypothesis, joint algebraic independence over the specified period field of the uncut values of orders zero through eleven on one density-one set of negative integers.

## v0.169.0

Independent Sunset Fibres (independent-sunset-fibres) uses a finite count and local inertia to prove that the joint dyadic Galois image on third cohomology for masses 1, 2, 4, 8, 16 at squared momenta 8 and 21 is open among symplectic similitudes with common multiplier, and bounds the number of exceptional integral tuples.

## v0.113.0

For distinct signed-permutation classes of spanning reduced subsystems in type BC, nonzero rational relations among their averaged Weyl densities need at least five terms, and a computer-assisted kernel calculation through degree ten gives minimum rank times support 48, attained only in rank six.

Added Principal Polarizations on Powers of Trace Kernels, including the exact exponent for cyclic extensions and the criterion for mixed products in the doubly transitive case.

## v0.114.0

Gaussian Rayleigh Quotients, Adjacent SLE(8) Partition Functions, and Real Periods (chapter gaussian-periods) identifies the normalized gap coefficient determinant for 2m strictly ordered real points, m ≥ 2, with the normalized adjacent boundary function and, for a rational spectral polynomial, recovers the total real Jacobian period in the chosen forms.

## v0.115.0

Testing Full Symplectic Monodromy by Mean Extension Orders (chapter extension-means) uses qualitative Sato–Tate over a number field to test full symplectic symmetry of a g-dimensional abelian variety (g ≥ 1) by a mean normalized extension order with a full symplectic auxiliary of dimension greater than g, or by the limiting median of partial means with 2 floor(g/2)+1 jointly full abelian surfaces.

## v0.117.0

Zeros from Split-Cubic Counts under the Riemann Hypothesis and Two Prime Estimates for Odd Symmetric Powers (chapter split-counts) gives a quadratic term, a constant and a cosine series with exponentially small remainder for a triangular sum of split counts, and recovers all zero multiplicities from any tail of the sum, assuming the Riemann hypothesis for the fixed positive odd symmetric power of the associated elliptic curve and two power-saving prime estimates.

Expanded Principal Polarizations on Powers of Trace Kernels with exact degree divisors, a fourth-power criterion and a threefold admitting principal polarizations over every completion but none over the rationals.

The chapter on Weyl densities now classifies the eight-term multiples of the degree-six relation and proves the sharp computer-assisted rank bound for compatible conjugacy of connected compact unitary subgroups with equal graph dimension data for identified abelianizations. It applies the bound under OpenAI's abelian-part comparison hypotheses.

## v0.118.0

The Lean companion covers three steps in this part. For Weyl densities it proves a five-term lower bound for polynomial relations under explicit evaluation hypotheses. For trace kernels it deduces cyclicity from an equivariant isomorphism between corresponding positive powers of the augmentation lattice and its dual for a faithful transitive action of a finite group on a nonempty finite set. For Gaussian periods it proves determinant positivity for continuous weights on closed intervals.

## v0.119.0

Transfers of Curve Classes on Powers of Odd Cyclic Trace Kernels (chapter trace-cycle-descent) computes the quotient by transfers on every positive power for a non-CM elliptic curve over ℚ and a cyclic extension of odd degree n greater than one. Mixed intersections of integral Cartier divisors individually defined over ℚ vanish there. The minimal class of any principal polarization over ℚ has order n.

## v0.121.0

Joint Symmetry from the Upper Tail of Extension Orders (chapter joint-extension-tails) uses qualitative Sato–Tate over a number field to test full joint symplectic symmetry on finite connected simple bipartite graphs with an edge and individual fullness in every positive dimension with one fixed full elliptic curve.

Cycle Weights on Four or Five Parallel Paths under Artin and Interpolation Hypotheses (chapter parallel-path-packets) identifies the elliptope of normalized cycle weights for effective packets on four or five internally disjoint paths between two distinct terminals in a finite simple graph, at prescribed positive energies with free endpoint masses and adjustable unary poles, assuming Artin holomorphy and critical-line zeros, zero counts and positive interpolation at a finite Galois level over ℚ containing the splitting field of x cubed minus x minus one.

## v0.122.0

Curve Classes and Split Torsors on Odd Galois Trace Kernels (chapter trace-kernel-actions) computes the action of invariant integral Hodge classes of curves modulo transfers on locally trivial split dual torsors for every positive trace-kernel power of a geometrically non-CM elliptic curve over a number field and a Galois extension of odd degree greater than one. Conditional on OpenAI's arithmetic data for y² = x³ − 4x² − 32x − 16 over ℚ, including mixed contacts for the quintic fields of conductors 11 and 241, the action for their compositum is faithful on powers with at least two factors, yet all outputs lie in the radical of a nonzero restricted Cassels–Tate pairing.

## v0.125.0

Finite Bounds and Growth of Symplectic Extension Means (chapter extension-growth) bounds symplectic commutant sums for proper positive-dimensional closed subgroups and, assuming product Sato–Tate equidistribution over a number field, recovers the dimension of a proper compact group from prime means of normalized extension orders taken before increasing the dimension of the full symplectic auxiliary.

## v0.126.0

Dyadic Signs and Frobenius Angle Ranks uses qualitative Sato–Tate for positive-dimensional abelian varieties over number fields to recover the distribution of reduction angle ranks from tracked sign words, taking the prime limit first. For Haar on USp(2g), g ≥ 1, positive counts at powers m·2^j for fixed integer m ≥ 1 and all j ≥ 0 are independent with common law Bin(g, 1/2) exactly when m > 2g.

Sharp Cutoffs for Determinants of Laurent Interval Sections (chapter finite-section-determinants) characterizes the common positive depths t at which resetting singular values strictly below exp(−t) to one on intervals of N consecutive sites recovers logarithmic Mahler measure from normalized log absolute determinants for every fixed nonzero integral Laurent polynomial. Exactly the depths tending to infinity with t/N tending to zero work.

## v0.128.0

Nef Twists and Euler Polynomials on Products of Curves (chapter nef-twists) proves that on a nonempty product of smooth connected complex projective curves, any fixed finite nonempty list of nef line bundle twists gives a real stable or identically zero Euler polynomial for each base line bundle, with stability for every base exactly when the sum of the twisting classes has positive top self-intersection.

## v0.129.0

Zeros up to Fixed Height from One Noisy Interval of Split Counts under the Riemann Hypothesis and Two Prime Means (chapter moving-intervals) recovers the central order and exact multiplicities at estimated ordinates through any fixed height for a fixed positive odd symmetric power of the elliptic curve of a cubic pencil, under its Riemann hypothesis and two prime means, from one sufficiently late interval of split counts with small weighted error or from a continuous signed transform using two such intervals with small uniform error in the transform.

## v0.131.0

Using qualitative Sato–Tate over a number field, we recover the local Frobenius polynomial of a fixed abelian variety of dimension g ≥ 1 at density one from g+1 extension orders and the traces of ⌊g/2⌋+1 elliptic probes whose joint compact group with the target is the product of its group and independent SU(2) factors.

## v0.133.0

Kernels and Determinants of Two-Branch Jacobian Height Jumps (chapter height-jump-kernels) identifies the full degree-zero demand kernel of the Green difference on a finite connected multigraph with parallel drawings modulo translations, allowing collapses, for two nonnegative resistance vectors of edgewise positive sum, and gives the normalized determinant for strictly positive vectors.

## v0.134.0

Symplectic Spectra from Weighted K3 Reductions with Full Orthogonal Image (chapter weighted-brauer-orders) obtains a symplectic spectral law on each determinant component from corrected Brauer orders and arithmetic lattice discriminants over two fields, assuming a polarized K3 surface over a number field, an abelian realization over that field, full special orthogonal or orthogonal compact image and abelian Sato–Tate equidistribution.

## v0.135.0

Conditional Descent for Three Families of Artin Twists (chapter normalized-twists) places normalized leading coefficients in their imaginary quadratic character fields for two nonabelian pairs on elliptic curves over the rationals and primitive quartic twists of positive multiplicity on abelian varieties principally polarized over the rationals, assuming good reduction at ramified primes, ordinary BSD, twist orders, compatible germs and the specified functional equations and root laws, including those for auxiliary constituents.

## v0.137.0

For a non-CM elliptic curve over ℚ and a cyclic extension of degree three or five, on the fourth or second trace-kernel power respectively with any principal polarization over ℚ, an effective integral one-cycle over ℚ of twice minimal class must be one geometrically integral generating curve of multiplicity one and normalization genus 8 to 13.

## v0.145.0

Minimum Coefficient Extensions and First Vanishing Layers (chapter coefficient-layers) determines the quotient type of every smallest finite continuous abelian coefficient extension killing a prescribed finite subgroup of first cohomology for a profinite group under a fixed prime-power exponent bound. Under the stated dualities it computes the first simultaneous vanishing layer for the constant embedding on compact degree three and finite local degree two in a number field tower with Galois group the p-adic integers.

- Under the Riemann hypothesis for a fixed positive odd symmetric power of the cubic pencil's elliptic curve, two blocks of exact split counts and quartic root counts give exact orders and exponentially accurate ordinates through any fixed positive height once the scale exceeds a threshold depending on the spectrum and height.

Added One Threshold for Element Orders in Galois Closures. For separable number field extensions of degree at least three and jointly full elliptic pairs, qualitative Sato–Tate gives element order frequencies from separately calibrated prime densities of normalized trace-kernel Tate–Shafarevich orders strictly above 81/256 over each fixed residue extension degree, with one fixed elliptic probe.
