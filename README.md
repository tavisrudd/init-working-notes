<!-- generated: header -->
# Working Notes in Mathematics and Statistics

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25574602-blue.svg)](https://doi.org/10.5281/zenodo.25574602) · Originally published 2026-12-23 ([10.5281/zenodo.25574603](https://doi.org/10.5281/zenodo.25574603))

Tavis Rudd · Working notes · December 2026
<!-- end -->

[Read the notes (PDF)](https://tavisrudd.github.io/init-working-notes/main.pdf) · [TeX source](main.tex) · [Build](#build)

<!-- generated: summary -->
This volume collects theorems with complete proofs, one topic to a chapter. Each chapter is self-contained and can be read without the others.
<!-- end -->

## Contents

<!-- generated: chapters -->
### Part A. Statistics and Information

1. **[Diminishing Returns of Rényi Entropy Hold Exactly for Orders One to Two](https://tavisrudd.github.io/init-working-notes/main.pdf#page=15).** On every infinite abelian group, Rényi entropy has diminishing returns under convolution exactly for orders from 1 to 2.
2. **[Priors for Prediction and the Bottom of the Fisher Spectrum](https://tavisrudd.github.io/init-working-notes/main.pdf#page=26).** For models with a simply transitive amenable group, and under integrability conditions, the best uniform gain in predictive risk over the Jeffreys prior is the decrease of a mean divergence between two posteriors when one observation is added; under further hypotheses, the sample size times this divergence tends to twice the bottom of the Laplace spectrum of the Fisher metric.
3. **[Two Draws Detect Positivity](https://tavisrudd.github.io/init-working-notes/main.pdf#page=43).** For any fixed number, at least two, of independent one-step moves of a reversible Markov kernel from the data, the Monte Carlo ratio statistics are e-values for every positive statistic exactly when the kernel is a positive operator.
4. **[Stein's Effect as a Schrödinger Condition](https://tavisrudd.github.io/init-working-notes/main.pdf#page=60).** For a normal mean, a prescribed continuous improvement of compact support on the risk of the sample mean is attainable exactly when a Schrödinger operator is subcritical.
5. **[The Maximum Likelihood Estimate Exists Exactly When No Complex Solution Is Missing](https://tavisrudd.github.io/init-working-notes/main.pdf#page=77).** In logistic regression with integer covariates of full rank, the maximum likelihood estimate exists exactly when the score equations have their full number of complex solutions, counted with multiplicity; this number counts chambers on a torus.
6. **[Rock-Paper-Scissors and Zero Skewness](https://tavisrudd.github.io/init-working-notes/main.pdf#page=92).** In the Bradley–Terry model with a translation-invariant prior, for rounds in which three players each win once, the overlap of the posteriors after two numbers of rounds is algebraic over ℚ(π) exactly when the numbers have the same parity; the integral behind the other case is 3π² times the density at zero of the skewness of five normal observations, whose value is quoted from an earlier paper.
7. **[Calabi's Metric Comes from an Exponential Family Only up to Dimension Nine](https://tavisrudd.github.io/init-working-notes/main.pdf#page=101).** Computer-assisted proof that no positive multiple of Calabi's Kähler–Einstein metric on the tube over a ball comes from an exponential family, or immerses even locally in projective Hilbert space, in any dimension n ≥ 10; for n ≤ 9 every multiple does, by a theorem of Caibăr, Loi and Mossa.
8. **[Squared Wasserstein Distance to a Gaussian Is Convex in Its Covariance](https://tavisrudd.github.io/init-working-notes/main.pdf#page=114).** For every law on a Euclidean space with finite second moment, the squared quadratic Wasserstein distance to a centred Gaussian law is a convex function of the covariance matrix of the Gaussian law; equivalently, every average of centred Gaussian vectors, however dependent, is dominated in convex order by the centred Gaussian vector with the averaged covariance matrix.
9. **[When the Logistic Regression Estimate Has a Formula](https://tavisrudd.github.io/init-working-notes/main.pdf#page=131).** For logistic regression with an intercept and one covariate, at doses rational up to shift and scale, the maximum likelihood estimate has a formula valid on an open range of real counts and totals, with roots, exponentials, logarithms, trigonometric functions and indefinite integrals over the data allowed, exactly when there are two distinct doses or three equally spaced ones.
10. **[Ratio Tests from Random Partitions Have Quantised Validity](https://tavisrudd.github.io/init-working-notes/main.pdf#page=147).** Draw two partitions of n points with positive weight q for each block of their join: the ratios of a statistic of the first to its conditional mean at the second, given the first, are e-values for every positive statistic and every n exactly when q is a positive integer, and, if only noncrossing partitions are allowed, exactly when q is a Jones index value.
11. **[Simple Cubic Variance Functions Are Associative Algebras](https://tavisrudd.github.io/init-working-notes/main.pdf#page=163).** Convex functions with a simple cubic variance function, the class that contains the exponential families of that name, correspond one to one, up to affine changes, to commutative associative algebras with a Lorentzian form, a chosen element and a base point, and such a function gives an infinitely divisible family exactly when its Kähler metric has nonpositive holomorphic sectional curvature at every point of its convex continuation.
<!-- end -->

The table of theorems at the front of the PDF gives the version in which each statement first appeared. New chapters go at the end of their part, so adding one does not change the existing numbers of chapters and theorems.

## Build

With GNU Make and Nix flakes enabled, run `make check`. It assembles the chapters in `chapters/`, compares the result with the tracked files in `assembled/`, rebuilds the PDF in an empty directory and compares it byte for byte with `main.pdf`. To build one chapter as a paper of its own, run `python3 build.py chapter PART/SLUG --pdf FILE` in the same environment.

<!-- generated: disclosure -->
## AI assistance disclosure

These working notes were developed with extensive assistance from Anthropic Claude, OpenAI Codex and Google Gemini, with the author directing the work and providing guidance and quality control. The systems assisted with proof exploration, literature research, exact computation, verification, and manuscript drafting and revision.

The notes are released early to put results on record. The author has not yet checked all of the arguments, computations, code and cited sources. Proofs and citations were reviewed by AI systems in separate sessions from those that drafted them. The chapters will go through further review by the author before they become papers. Errors may remain, and later versions will correct those that are found. The author assumes responsibility for all content.
<!-- end -->

## Citation

<!-- generated: citation -->
Tavis Rudd, *Working Notes in Mathematics and Statistics*, working notes, December 2026, DOI [10.5281/zenodo.25574602](https://doi.org/10.5281/zenodo.25574602).
<!-- end -->

## License

Creative Commons Attribution 4.0 International. [License text](LICENSE)
