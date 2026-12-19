# $p$-adic Lattices for Cryptography

[![tests](https://github.com/Synthettikk/p-adic-Lattices-for-Cryptography/actions/workflows/tests.yml/badge.svg?branch=main)](https://github.com/Synthettikk/p-adic-Lattices-for-Cryptography/actions/workflows/tests.yml)

> **Restructuring in progress.** This repository is being turned into the
> `padic_lattices` package (see issue #1). The original scripts are archived at tag
> [`archive-2026-08`](https://github.com/Synthettikk/p-adic-Lattices-for-Cryptography/tree/archive-2026-08).

This repository provides the first implementations (in Sagemath) of recent algorithms on $p$-adic lattices for cryptography. The mathematical references are listed at the bottom of this README.

The code examples below are proof-of-concept implementations intended to illustrate the feasibility of the algorithms. While not optimized for production yet, they provide a solid foundation for further development and demonstrate that these theoretical methods can be realized in practice.


## Mathematical context

We denote by $\mathbb{Q}_p$ the field of $p$-adic numbers.
Vector spaces over $\mathbb{Q}_p$ are here $V = \mathbb{Q}_p^n$ where $n \geq 2$ is an integer. $N$ is an ultrametric norm over $V$ and $\mathcal{L}$ is a $p$-adic lattice in $V$.
Finally, $K/\mathbb{Q}_p$ is a field extension of degree $n$.

Recently, LVP (Longest Vector Problem) and CVP (Closest Vector Problem) were introduced in $p$-adic lattices with good hope that they could become hard problems for post-quantum cryptography. More recently, it was shown that an orthogonal basis enables efficient resolution of these problems.
However, finding an orthogonal basis is proved hard when access to the norm
is given by an oracle, but becomes straightforward with a diagonal representation of $N$ or with the extended $p$-adic absolute value $|\cdot|_p$
on an extension $K = \mathbb{Q}_p[X]/ (P)$ when $P$ is known.


## Implemented algorithms (13)

In alphabetic order : 

- **[Commensurability criterion](./src/commensurability_criterion.py)** Gives a poly-time criterion to determine whether a basis is $N$-orthogonal (needs a diagonal representation of the norm $N$).

- **[CVP naive](./src/CVP_naive.py)** First algorithm that solves the CVP in the special case of an extension $K/\mathbb{Q}_p$, in exponential time. This code may have problems. Another one is given below (see orthogonalisation with oracle).

- **[CVP with orthogonal basis](./src/CVP_ortho_basis.py)** Poly-time algorithm solving the CVP with the help of an $N$-orthogonal basis.

- **[Decision orthogonality with oracle](./src/decide_ortho_oracle.py)** Algorithm deciding whether a basis of $V$ is $N$-orthogonal when the norm is given as an oracle, achieving the lower bound (which is exponential).

- **[Decision $ \| \cdot \|_{\infty} $-orthogonality](./src/decide_N-infty_ortho.py)** Poly-time algorithm deciding whether a basis of $V$ is orthogonal when $N$ is the usual infinity norm.

- **[Decision $ \| \cdot \|_{\infty} $-orthogonality with SNF](./src/decide_N-infty_ortho_SNF.py)** Poly-time algorithm deciding whether a basis of $V$ is orthogonal when $N$ is the usual infinity norm, using the Smith Normal Form over $\mathbb{Z}_p$.

- **[LVP naive](./src/LVP_naive.py)** First algorithm that solves the LVP in the special case of an extension $K/\mathbb{Q}_p$, in exponential time.

- **[LVP with orthogonal basis](./src/LVP_ortho_basis.py)** Poly-time algorithm for solving the LVP with the help of an $N$-orthogonal basis.

- **[Norms over $ \mathbb{Q}_p $](./src/norms_over_Qp.py)** Module for easier use of any norm over $\mathbb{Q}_p$.

- **[Pseudo-inverse metric criterion](./src/pseudo_inverse_criterion.py)** Gives a poly-time criterion to determine whether a basis is $N$-orthogonal (needs a diagonal representation of the norm $N$). Not as good as the commensurability criterion.

- **[Orthogonalization and CVP with oracle](./src/DESCEND.py)** Provides an algorithm for orthogonalizing any basis of V when the norm is given as an oracle, achieving a polynomial-factor approximation of the lower bound (which is exponential).

- **[Orthogonalization of $ K/\mathbb{Q}_p $](./src/orthogonalize_K.py)** Provides a poly-time algorithm for orthogonalizing an extension $K/\mathbb{Q}_p$ seen as a vector space over $\mathbb{Q}_p$ with norm $|\cdot|_p$.

- **[Orthogonalization of $ \mathcal{L} $](./src/ortho_lattice_with_base_V.py)** Provides a poly-time algorithm for orthogonalizing a lattice $\mathcal{L}$ with the help of an $N$-orthogonal basis of the vector space V.



## References

- **On Some Computational Problems in Local Fields**, Yingpu Deng, Lixia Luo and Guanju Xiao (https://eprint.iacr.org/2018/1229.pdf)

- **Norm Orthogonal Bases and Invariants of p-adic Lattices**, Chi Zhang, Yingpu Deng and Zhaonan Wang (https://arxiv.org/abs/2311.17415v3)

- **Notes on the LVP and CVP in p-adic Fields**, Chi Zhang and Mingqian Yao (https://arxiv.org/abs/2512.24207v3)

- **Notre article**, Pierre Fromonot, Tristan Vaccon, Mercedes Haiech (futur lien vers arxiv par ex)

- **eventuellement le memoire**, Pierre Fromonot (futur lien vers hal ou portfolio)
