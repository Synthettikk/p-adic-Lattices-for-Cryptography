# Use of generative AI

This statement describes how generative AI was used in this repository, following
the AI usage policy of the Journal of Open Source Software.

## Tools

- Claude (Anthropic), through claude.ai: Claude Fable 5.2 and Claude Opus 5.5,
  November and December 2026.

## Where and how it was used

- **Code.** The `padic_lattices` package (modules, tests, examples and experiment
  scripts) was first drafted with Claude, from the original scripts of this
  repository and from the article *On the Complexity of Computing with p-adic
  Lattices*. It is merged into `main` one module at a time; each pull request
  states what was reviewed, changed or rewritten by hand.
- **Infrastructure and documentation.** First drafts of the CI configuration,
  README, contribution guide, changelog, citation file and templates.
- **Not used for:** The mathematical results and proofs,
   the original scripts archived at tag `archive-2026-08`, decisions like exact norm values, sagemath usage, or the core algorithms.

## Human review and responsibility

- The core design decisions were made by the maintainer: exact norm values
  instead of floating-point numbers, SageMath as the only computing environment,
  SageMath p-adic numbers as the only scalars, SageMath linear algebra, and the
  removal of the naive LVP/CVP algorithms.
- Every line is read by the author/maintainer before it is merged, and the tests are run
  locally under SageMath and in the CI.
- The authors take full responsibility for the code and its correctness.
