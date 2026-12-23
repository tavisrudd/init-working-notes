<!-- generated: header -->
# Working Notes in Mathematics and Statistics

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25574602-blue.svg)](https://doi.org/10.5281/zenodo.25574602) · Originally published 2026-12-23 ([10.5281/zenodo.25574603](https://doi.org/10.5281/zenodo.25574603))

Tavis Rudd · Working notes · December 2026
<!-- end -->

[Read the notes (PDF)](https://tavisrudd.github.io/init-working-notes/main.pdf) · [TeX source](main.tex) · [Build](#build)

<!-- generated: summary -->
This volume collects theorems with complete proofs, one topic to a chapter. Each chapter is self-contained and can be read without the others. On every infinite abelian group, Rényi entropy has diminishing returns under convolution exactly for orders from 1 to 2. For models with a simply transitive amenable group, and under integrability conditions, the best uniform gain in predictive risk over the Jeffreys prior is the decrease of a mean divergence between two posteriors when one observation is added; under further hypotheses, the sample size times this divergence tends to twice the bottom of the Laplace spectrum of the Fisher metric. For any fixed number, at least two, of independent one-step moves of a reversible Markov kernel from the data, the Monte Carlo ratio statistics are e-values for every positive statistic exactly when the kernel is a positive operator. For a normal mean, a prescribed continuous improvement of compact support on the risk of the sample mean is attainable exactly when a Schrödinger operator is subcritical. In logistic regression with integer covariates of full rank, the maximum likelihood estimate exists exactly when the score equations have their full number of complex solutions, counted with multiplicity; this number counts chambers on a torus. In the Bradley–Terry model with a translation-invariant prior, for rounds in which three players each win once, the overlap of the posteriors after two numbers of rounds is algebraic over ℚ(π) exactly when the numbers have the same parity; the integral behind the other case is 3π² times the density at zero of the skewness of five normal observations, whose value is quoted from an earlier paper.
<!-- end -->

## Contents

<!-- generated: chapters -->
### Part A. Statistics and Information

1. **[Diminishing Returns of Rényi Entropy Hold Exactly for Orders One to Two](chapters/statistics-and-information/renyi-diminishing-returns/chapter.tex).** On every infinite abelian group, Rényi entropy has diminishing returns under convolution exactly for orders from 1 to 2.
2. **[Priors for Prediction and the Bottom of the Fisher Spectrum](chapters/statistics-and-information/priors-for-prediction/chapter.tex).** For models with a simply transitive amenable group, and under integrability conditions, the best uniform gain in predictive risk over the Jeffreys prior is the decrease of a mean divergence between two posteriors when one observation is added; under further hypotheses, the sample size times this divergence tends to twice the bottom of the Laplace spectrum of the Fisher metric.
3. **[Two Draws Detect Positivity](chapters/statistics-and-information/two-draws-detect-positivity/chapter.tex).** For any fixed number, at least two, of independent one-step moves of a reversible Markov kernel from the data, the Monte Carlo ratio statistics are e-values for every positive statistic exactly when the kernel is a positive operator.
4. **[Stein's Effect as a Schrödinger Condition](chapters/statistics-and-information/stein-effect-schrodinger/chapter.tex).** For a normal mean, a prescribed continuous improvement of compact support on the risk of the sample mean is attainable exactly when a Schrödinger operator is subcritical.
5. **[The Maximum Likelihood Estimate Exists Exactly When No Complex Solution Is Missing](chapters/statistics-and-information/mle-exists-no-missing-solution/chapter.tex).** In logistic regression with integer covariates of full rank, the maximum likelihood estimate exists exactly when the score equations have their full number of complex solutions, counted with multiplicity; this number counts chambers on a torus.
6. **[Rock-Paper-Scissors and Zero Skewness](chapters/statistics-and-information/rock-paper-scissors-zero-skewness/chapter.tex).** In the Bradley–Terry model with a translation-invariant prior, for rounds in which three players each win once, the overlap of the posteriors after two numbers of rounds is algebraic over ℚ(π) exactly when the numbers have the same parity; the integral behind the other case is 3π² times the density at zero of the skewness of five normal observations, whose value is quoted from an earlier paper.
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
