# Changelog

All notable changes to this project are documented in this file.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Added

- Package skeleton `padic_lattices` (pyproject, smoke tests).
- Continuous integration with SageMath (conda).
- Contribution guide, citation file, AI usage statement, issue and pull request templates.
- Exact norm values (`NormValue`) and the exceptions of the library.
- SageMath helpers for p-adic scalars, vectors and matrices.
- Linear algebra delegated to SageMath: inverse, Smith normal form over Z_p,
  rank and kernel over GF(p).

### Changed

- README: notice about the ongoing restructuring. The original scripts are archived
  at tag [`archive-2026-08`](https://github.com/Synthettikk/p-adic-Lattices-for-Cryptography/tree/archive-2026-08).
- p-adic precision follows SageMath's conventions: a number is zero when it is
  zero at the working precision.
