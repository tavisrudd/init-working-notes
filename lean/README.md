# Lean companion to Working Notes in Mathematics and Statistics

The six modules prove results about permutation lattices, polynomial
relations, finite sums and real matrices. Four comparisons identify parts
of arguments in the notes. Each leaves some hypotheses or conclusions
outside the formal result.

| Chapter | Statement | Lean result and boundary |
| --- | --- | --- |
| trace-kernel-powers | `thm:powers` | Cyclicity follows from an equivariant equivalence of lattice powers. One must still pass from abelian varieties to the lattices. |
| weyl-density-relations | `thm:support` | A polynomial relation has at least five terms under explicit evaluation hypotheses. Their realization and the examples attaining five are separate questions. |
| finite-convolution-powers | `prop:convol` | Subset convolution respects shifts and strict coefficient positivity. Real stability and cumulants lie outside this calculation. |
| gaussian-periods | `thm:shadow` | The determinant calculation gives positivity for continuous weights on closed intervals. The branch-point singularities and the period identification need additional arguments. |

Two modules stand separately. `MinimalKillingModule` bounds the size of
an extension in terms of the kernel on first cohomology.
`QuotientWalkMonotonicity` compares finite return weights under a group
homomorphism. Its four-step example counts all 256 words by kernel
reduction with `decide`. It gives a lower bound for truncated sums, with
no assertion about convergence.

## Read a comparison

From this directory, use Python 3.11 or later. The first command lists
the four labels and two module names accepted by the second.

```sh
python3 -B verification/review_claim.py
python3 -B verification/review_claim.py thm:powers --types
```

The output gives the mathematical assumptions, conclusion, proof route,
limitations, fully qualified declarations and source locations.
The chapter comparisons also include the exact normalized statement
and its digest. There is no claim of complete coverage of any chapter.

## Verification

The pins are Lean `v4.32.0-rc1` and Mathlib
`571b8a8e54219b4d393f75f4b8653fac08197fcc`.
`TavisRudd.Papers.InitWorkingNotes.PaperInterface` imports the six modules.
`TavisRudd.Papers.InitWorkingNotes.Verification.AxiomAudit` queries every
explicitly named public declaration in them. The audit accepts only
`propext`, `Classical.choice` and `Quot.sound`, and requires the exact list
recorded for each declaration. Of 89 declarations, six use no axioms,
five use only `propext`, one uses only `Quot.sound`, seven use these
two together and 70 use all three. The audit compares each printed
elaborated type in full after whitespace normalization, including the
four elided proofs described in `verification/README.md`.
A matching type does not establish correspondence with the mathematical
text or discharge a hypothesis of that type.

Run the source checks and negative controls from this directory.

```sh
make formal PYTHON=python3
```

These checks need the four TeX files in the adjoining chapters tree.
They do not invoke Lean. To compare a separate successful elaboration,
supply the full standard output of the audit target.

```sh
make formal-audit PYTHON=python3 AXIOM_LOG=/path/to/stdout.log
```

A cached target can omit the queries. In that case use the complete
output from a fresh elaboration against the built interface.

### Guarded replay

The following example uses the development repository's external queue
and Nix environment. Start at that repository's root with a clean package,
its checked-in manifest and the indicated cores available.

```bash
paper=papers/init-working-notes
ns=TavisRudd.Papers.InitWorkingNotes
lean/scripts/lean-build-queue.py build --lean-root "$paper/lean" \
  --cores 20-23 --profile single --threads 1 --foreground 3600 \
  --error-lines 8 --cache-mode require \
  "$ns.Algebra.TraceKernelPolarizability" "$ns.Algebra.MinimalKillingModule" \
  "$ns.Algebra.WeylSyzygyIdeal" "$ns.Combinatorics.CycleConvolutionCones" \
  "$ns.Analysis.QuotientWalkMonotonicity" "$ns.Geometry.MCurvePeriodDeterminant" \
  "$ns.PaperInterface" "$ns.Verification.AxiomAudit"
```

Require a successful final queue result for all targets. Set `run` to
the absolute run directory and compare the complete capture.

```bash
logs=("$run"/logs/"$ns.Verification.AxiomAudit.quiet"/*/*/stdout.log)
test "${#logs[@]}" -eq 1 && test -f "${logs[0]}" &&
  make -C "$paper/lean" formal-audit PYTHON=python3 AXIOM_LOG="${logs[0]}"
```

See `verification/README.md` for the inventory and comparison criteria.
Citation and license are those of the enclosing volume.
