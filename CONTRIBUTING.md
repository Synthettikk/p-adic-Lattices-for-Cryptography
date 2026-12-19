# Contributing

Thank you for your interest in `padic_lattices`. Questions, bug reports and
suggestions are welcome as GitHub issues.

## Setting up

The package needs SageMath. The simplest way is a conda environment:

```bash
conda env create -f environment.yml
conda activate padic-lattices
python -m pytest
```

Any environment where `import sage.all` works is fine.

## Workflow

1. Open an issue first for anything larger than a typo, so that we can discuss it.
2. Create a branch from `main` and keep each pull request small: one topic per PR.
3. Add tests for new code. All tests must pass locally and in the CI.
4. Open the pull request with the template and link the issue it closes.
5. Pull requests are merged with "Squash and merge" once the CI is green and the
   code has been reviewed.

## Conventions

- Everything public (code, comments, docstrings, commit messages, issues) is written in English.
- **Notation follows the articles:** `p` the prime, `n` the dimension, `m` the rank
  of a lattice, `N` a norm, `(A, c)` a diagonal representation, `nu_max` and `l_max`
  for the largest commensurability multiplicities. Vectors are the columns of a matrix.
- **Exact norm values, SageMath precision.** Norm values are exact (`NormValue`);
  floating-point numbers are not used. Scalars are SageMath p-adic numbers
  (`Qp(p, prec)`), and rational inputs are converted to them. p-adic computations
  follow SageMath's conventions: they run at the working precision, and a number
  is zero when it is zero at that precision (`x.is_zero()`). Results are correct
  as soon as the precision is large enough.
- If generative AI helped with a contribution, say so in the pull request
  (see `AI_USAGE.md`).
