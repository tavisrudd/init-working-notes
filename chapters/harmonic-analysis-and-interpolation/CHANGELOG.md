# Harmonic Analysis and Interpolation: changes

## v0.223.0

- Added Single Layers Detect Green Kernel Order. For bounded measurable nonnegative densities on the unit string with free left and fixed right ends, the chapter characterizes pointwise Green dominance over all common bounded measurable nonnegative backgrounds and positive scales on jointly subcritical pairs by subcriticality preservation over all positive scales and single rectangular backgrounds of arbitrary positive height and width below any fixed positive ceiling.
- Added Sharp Width for Finite Differences. For each positive integer m and finite sequences of real Hilbert space vectors paired with unit directions, dimension m suffices for the directions without increasing any Hilbert–Schmidt norm of the order m forward differences of the outer products. A common upper bound can force dimension m.
- Added Continuous Families of Factors at a Zero. For integers d ≥ 1 and 0 ≤ k ≤ m−1, a continuous Cᵏ family of ℝᵈ-valued factors of x²ᵐ on [−1,1] indexed by a nonempty compact metric space admits uniform Cᵏ approximation by continuous C∞ families of factors exactly when the endpoint maps of the quotient by xᵐ are homotopic in the unit sphere.
- Added Stability of the Narrow Layer Test. For fixed positive exponent and sufficiently small width, the chapter gives the least loss in the difference of maximal means over normalized free column powers (including the uniform limit) and normalized critical layer powers through the last radius of linearity. The radius is a lower bound on the L¹ distance of measurable [0,1]-valued tests on the unit interval from the optimal upper tail.

## v0.220.0

- Added Two Smooth Squares on a Line or Circle. Every smooth nonnegative function on an open real interval or a circle is a sum of two squares of smooth real functions.

## v0.219.0

- Added Spectral Delay and the Cost of Extrapolation. Fix positive B,T and an infinite compact E inside (0,B) with finite polynomial extrapolation exponent g at B. Consider Laplace transforms F of real signed measures of total variation at most D ≥ 1 on varying compact delay sets S in [0,T] of at least two points, with F(0) = 0 and F(B) = 1. The negative log of the minimum uniform norm on E is asymptotic to g times the largest degree whose factorial is at most D times the monic minimax norm on S, as that degree diverges.
- Added The Supremum for Strings with Fixed Inventory. Fix positive lengths of finitely many distinct positive impedances (at least two) on a string free at the left and clamped at the right, with density equal to squared impedance. For p strictly between one half and one, no finite layering maximizes the sum of inverse angular frequencies raised to 2p.
- Added How an Optimal Delay Pattern Changes. Fix positive B,T and infinite compact E inside (0,B). Among real signed measures on [0,T] with Laplace transform F satisfying F(0) = 0 and F(B) = 1, the minimizer of the uniform norm of F on E is unique at each finite feasible total variation budget. Its ordered masses realize every positive number of sign changes as the budget varies.
- Added Why an Optimal String Must Mix. Fix positive lengths of finitely many distinct positive impedances (at least two) on a string free at the left and clamped at the right. Measurable fractions preserve those lengths and average the squared impedances to give the density. For p strictly between one half and one, every maximizer of the sum of inverse angular frequencies raised to 2p mixes materials almost everywhere on a common interval of positive length.
- Added Spectral Delays from Diffusion on a String. For a free-left, clamped-right string of length S and mass W with integrable density positive almost everywhere, order the positive angular frequencies increasingly and let Ω be the Nth. For positive T and any M ≥ 2 of the first N frequencies ω, the monic minimax norm of degree 1 ≤ d ≤ M − 1 on the delays T(ω/Ω)² is at least Tᵈ exp(−14d(1 + Ω√(SW)/M)).

## v0.162.0

Binary Ghosts, Sharp Cyclotomic Support Optimality, and Density Dichotomy for Finite-Window Discrete Tomography (chapter binary-ghosts-finite-windows) proves simultaneous multi-window binary-ghost equivalence and decidability on finitely generated Abelian groups, gives a socle axis-tomography proof of the sharp minimum-support bound 2^{\omega(n)} and complete extremal classification for cyclotomic ghosts on Z/nZ and Z (crediting Bhagat and Sarma for the finite-field dual-code minimum weight), gives an unconditional rank-<= 1 proof, and establishes a decidable torsion-coset binary-ghost density dichotomy on Z^d (building on Ganz's automatic-periodicity dichotomy).

## v0.157.0

F1. Fourier Zeros of Positive Functions on the Line and a Half-Line now credits Faxén for the
whole-line zero condition and explains how the construction without sign constraints follows from
his proof on translates.

F3 credits Faxén’s strip theorem and weighted translate criterion and distinguishes the positive
annihilator.

F5. Spherical Fourier Zeros and Simultaneous Derivative Bounds now relates the necessary integral
test at full strip width to Faxén’s strip form of Jensen’s inequality.

F17 explains how Faxén’s strip and translate arguments give the completeness criterion and separates
the positive construction.

## v0.151.0

F3 explains which polynomial weights the results of Ascensi and Bruna already cover for simple zeros and where multiplicity enters the argument.

## v0.146.1

F2 compares the exponents for square-free powers with those of FitzGerald and Horn for entrywise matrix powers.

## v0.112.0

Fourier Zeros of Positive Exponentially Decaying Functions (chapter positive-fourier-zeros) gives the exact condition for symmetric locally finite nonzero real frequencies with symmetric positive integer minimum orders to be Fourier zeros of an even smooth majorant of exp(−b|x|) with nonnegative transform and all derivatives, including order zero, bounded by constants times exp(−b|x|) for fixed b > 0.

## v0.114.0

Infinite Divisibility and Critical Exponents for Finite Additive Convolution (chapter finite-convolution-powers) characterizes monic real multiaffine polynomials with real stable roots under convolution of all positive integer orders, and determines the universal nonnegative stability exponents for each positive number of variables and for finite free addition in each positive degree.

## v0.116.0

Fourier Zeros of Positive Functions on the Line and a Half-Line extends the whole-line result with the exact half-line criterion for symmetric locally finite nonzero real frequencies and symmetric positive integer minimum orders mγ. At any fixed positive exponential rate, smooth support on the closed positive ray, strict interior positivity, decay of every derivative including order zero at that rate and Fourier zeros of at least these orders are possible exactly when the sum of mγ/(1 + γ²) is finite. For symmetric locally finite nonzero real frequencies whose sum of exp(−|γ|^(1/4)) is finite, strict interior positivity and flat Fourier zeros hold with a real Schwartz function supported on that ray.

## v0.117.0

Exact Zeros in a Strip and Convolution Roots of Positive Densities (chapter exact-positive-zeros) realizes locally finite nonzero real frequencies in opposite pairs of equal positive integer orders satisfying the strip sum at positive decay rate b as the complete characteristic function zeros with those orders in the open strip of half-width b, with one positive even density comparable to exp(−b abs(x)) admitting exactly the common positive divisors as convolution root orders.

Infinite Divisibility and Critical Exponents for Finite Additive Convolution now credits Arizmendi and Perales for the univariate Hermite classification and explains its implication for the local question.

## v0.118.0

The Lean companion covers the shift identity and strict coefficient positivity for subset convolution in Infinite Divisibility and Critical Exponents for Finite Additive Convolution. The comparison leaves real stability and cumulants outside the formal proof.

## v0.120.0

Exponential Sums for Bilateral Laplace Transforms (chapter bilateral-approximation) compares m real exponential terms with rank m for the midpoint kernel on a fixed nondegenerate compact interval inside (−b,b). For b positive and a measurable density globally comparable almost everywhere to the two-sided exponential of rate b, even signed rules cost a factor of order √m in uniform error.

## v0.121.0

Spherical Fourier Zeros and Simultaneous Derivative Bounds (chapter spherical-fourier-zeros) characterizes exact spheres with even positive orders at positive exponential decay rate in every dimension and gives the integral test for adding all derivative bounds with some finite constant to any already feasible tube divisor with the same two-sided decay and nonnegative real spectrum.

## v0.123.0

Exterior Replicas of Fourier Jets Under a Line Interpolation Estimate (chapter exterior-replicas) assumes OpenAI’s quantitative positive Hermite interpolation theorem on the line. In every dimension, it matches the Fourier jets of any real compactly supported smooth function on spheres of positive radii whose total multiplicity in each unit interval grows at most logarithmically with the radius. One nonnegative smooth function on arbitrarily distant geometric annuli supplies all the jets with any prescribed exponential decay of all derivatives.

Critical Pulses for Layered Strings with Mixed Ends (chapter string-pulses) characterizes the atomic part of finite complex pulses on the centered round-trip interval with vanishing mean square Fourier response on the modes of growing positive frequency intervals for a finite string with positive layer times and impedances, one free end and one clamped end.

## v0.124.0

Uniform Fourier Recovery on Products of Radial Blocks (chapter block-fourier-recovery) gives the sharp logarithmic rate on nondegenerate compact folded boxes under product exponential decay for separately radial classes containing a fixed Gaussian perturbation ball modulo finitely many linear conditions and for the full class with fixed divisor, nonnegative transform, finitely many linear conditions and strict margins on the lower envelope and all derivative bounds.

## v0.125.0

The Cost of Fourier Zeros under Two Positivity Constraints (chapter fourier-sign-cost) gives uniform logarithmic bounds away from zero and the cost with and without spectral positivity for one pair approaching zero at fixed minimum order and fixed feasible derivative allowances.

## v0.129.0

First Failure Degrees for Fractional Convolution Powers (chapter convolution-powers) gives a common asymptotic for the first nonreal Appell root, infeasible moment list and negative formal even moment for powers of a fixed sum of independent square-biased standard normals divided by positive zeros, one per occurrence, with nonempty zero set and summable inverse squares counted with multiplicity, near any positive exponent making every scaled multiplicity integral.

## v0.130.0

Prescribed Cumulants at Fixed Strip Zeros (chapter prescribed-cumulants) allows any finite list of higher even cumulants at every sufficiently large variance for a nonempty symmetric divisor of nonzero real frequencies with positive even orders satisfying the strip sum, retaining both positivities and all compatible convolution roots.

## v0.132.0

Fourier Zeros on Complex Quadrics under Exponential Decay (chapter complex-quadrics) gives an exact prescription under a disk entropy condition and a sharp window test for minimum orders in every dimension.

Cyclic Samples and Exact Real Fourier Zeros (chapter cyclic-sample-lifts) gives the sign and summability tests for real even cyclic samples, prescribed orders at exactly the forced real Fourier zeros and one derivative bound per smooth even lift with two-sided exponential decay and nonnegative transform.

## v0.134.0

Prescribing the First Failing Degree and the Real-Root Threshold (chapter first-failure-times) realizes any positive threshold for algebraic finite free powers of imaginary moment polynomials at a fixed first failing even degree at least four, at each sufficiently large variance, retaining the nonempty symmetric strip divisor of Chapter F11 and all compatible ordinary roots.

Fourier Zeros at the Critical Tube Width (chapter critical-separators) gives an explicit discrete sample in every dimension at least two for which bounded separation on the unit tube from its imaginary slice permits the prescribed zeros while a nonnegative input of positive mass bounded by a multiple of exp(−‖x‖) cannot have them.

Minimax Garbling of Binary Experiments Across Affinity Orders (chapter minimax-garbling) gives sharp inverse-square constants for common finite channels under uniform affinity and log affinity losses over orders from zero to one, for equivalent laws with geometric mean log likelihood density comparable to a two-sided exponential of rate greater than one half.

## v0.138.0

Weighted Exponential Completeness Under Logarithmic Perturbations (chapter logarithmic-weights) retains the exponential divergence test for nonzero real frequencies locally finite on the line with finite positive integer orders in weighted Lebesgue norms of finite exponent at least one with measurable norm multiplier and the weighted continuous space vanishing at infinity with continuous norm multiplier when the log norm multiplier equals −b abs(x) up to O(1 + abs(x)/log(e + abs(x))ᵖ) globally for positive b and p greater than one.

Relative Precision for Power Sums from Sparse Equal-Prior Risks (chapter sparse-risk-recovery) bounds power-sum errors from late equal-prior risks at sizes separated by factors of at least two and gives the sharp log-error exponent on receding tails for opposite unit tilts of sums of independent square-biased standard normals with positive scales whose squares sum to a value between distinct fixed positive finite bounds.

## v0.139.0

Sharp Support Radii for Positive Measures with Repeated Fourier Zeros on a Grid (chapter repeated-grid-zeros) gives the sharp centered radius and unique extremizer for probabilities with zeros of order at least m at the first q positive multiples of a positive spacing, for positive integers m and q. For positive measures with unit Fourier response at the first harmonic and zeros of order at least m at harmonics 2 through q+1, it determines the least radius at minimum mass.

## v0.142.0

Least-Favourable Orders for Affinity and Log Affinity (chapter least-favourable-orders) gives the two distinct support transitions for a pure Laplace weight just below rate 3/2 in high-rate minimax quantization and the sharp threshold for universal finite support among comparable weights of rate greater than one half.

## v0.143.0

The Smallest Ball Cancelling Odd Harmonics on Three Axes (chapter three-frequency-constraints) determines the least closed ball about zero carrying a probability with Fourier zeros at all odd multiples of a common positive frequency on three unit directions with equal negative pairwise inner products and classifies every minimizing law.

- Heat Scale Counts for Inverse Powers at Fixed Relative Error. For each fixed positive power and fixed relative tolerance in (0,1) on [1, Λ], Λ > 1, the ripple of the geometric rule determines the minimum positive heat term count up to bounded error. The lower bound allows arbitrary real times and uncounted negative coefficients.

For nonzero finite positive measures as uniform log error tends to zero, Sharp Score Bounds for Positive Exponential Transforms on Intervals and Spheres (chapter sharp-score-transfer) gives sharp asymptotics for longitudinal score gaps at the center and endpoints of a segment (Laplace transforms with fixed positive product of segment length and common support radius) and for intrinsic score gaps on a full unit sphere of positive dimension (exponential dot product kernel at fixed positive scale).
