import itertools
import random

import pytest
from sage.all import (QQ, ZZ, Qp, diagonal_matrix, identity_matrix, matrix,
                      random_matrix, set_random_seed)

from padic_lattices.errors import SingularMatrixError
from padic_lattices.linalg import (invariant_valuations, inverse,
                                   kernel_vector_mod_p, rank_mod_p)


def random_padic_matrix(p, n, prec, rng, exponents=(-2, 2)):
    """``U * diag(p^a_1, ..., p^a_n) * V`` with ``U``, ``V`` unimodular integer
    matrices; returns the matrix and the sorted list of the ``a_i``."""
    U = random_matrix(ZZ, n, n, algorithm="unimodular")
    V = random_matrix(ZZ, n, n, algorithm="unimodular")
    a = [rng.randint(*exponents) for _ in range(n)]
    D = diagonal_matrix(QQ, [QQ(p) ** e for e in a])
    return (U * D * V).change_ring(Qp(p, prec)), sorted(a)


@pytest.mark.parametrize("p, n", [(2, 3), (3, 4), (5, 5)])
def test_inverse_of_padic_matrices(p, n):
    set_random_seed(100 * p + n)
    rng = random.Random(100 * p + n)
    K = Qp(p, 40)
    for _ in range(10):
        M, _ = random_padic_matrix(p, n, 40, rng)
        N = inverse(M)
        assert all(x.is_zero() for x in (M * N - identity_matrix(K, n)).list())


def test_inverse_of_exact_matrices():
    M = matrix(QQ, [[1, 2], [3, 4]])
    assert inverse(M) * M == identity_matrix(QQ, 2)
    assert inverse([[2, 0], [0, 5]]) == matrix(QQ, [[QQ(1) / 2, 0], [0, QQ(1) / 5]])


def test_singular_and_non_square_matrices():
    with pytest.raises(SingularMatrixError):
        inverse(matrix(QQ, [[1, 2], [2, 4]]))
    with pytest.raises(SingularMatrixError):
        inverse(matrix(Qp(5, 20), [[1, 2], [2, 4]]))  # singular at the working precision
    with pytest.raises(ValueError):
        inverse(matrix(QQ, [[1, 2, 3], [4, 5, 6]]))


@pytest.mark.parametrize("p, n", [(2, 3), (3, 4), (5, 5)])
def test_invariant_valuations_of_padic_matrices(p, n):
    set_random_seed(200 * p + n)
    rng = random.Random(200 * p + n)
    for _ in range(10):
        M, exponents = random_padic_matrix(p, n, 40, rng)
        # U and V are invertible over Z_p, so the elementary divisors are the p^a_i
        assert invariant_valuations(M, p) == exponents


def test_invariant_valuations_of_rectangular_and_singular_matrices():
    K = Qp(3, 30)
    assert invariant_valuations(matrix(K, [[3, 0], [0, 9], [0, 0]]), 3) == [1, 2]
    assert invariant_valuations(matrix(K, [[1, 2], [2, 4]]), 3) == [0]  # rank 1
    assert invariant_valuations(matrix(QQ, [[1, 0], [0, QQ(2) / 9]]), 3) == [-2, 0]


def test_rank_and_kernel_mod_p():
    assert rank_mod_p([[1, 1]], 5) == 1
    assert kernel_vector_mod_p([[1, 1]], 5) == [1, 4]
    assert kernel_vector_mod_p([[1, 0], [0, 1]], 5) is None
    assert rank_mod_p([[2, 4], [1, 2]], 3) == 1
    assert rank_mod_p([[5, 10]], 5) == 0
    assert rank_mod_p(matrix(ZZ, [[1, 1]]), 5) == 1
    assert kernel_vector_mod_p([], 3, ncols=2) == [1, 0]


@pytest.mark.parametrize("p", [2, 3])
def test_rank_and_kernel_mod_p_against_brute_force(p):
    rng = random.Random(p)
    for _ in range(30):
        rows = [[rng.randrange(p) for _ in range(3)] for _ in range(rng.randint(1, 3))]
        solutions = [x for x in itertools.product(range(p), repeat=3)
                     if all(sum(a * b for a, b in zip(row, x)) % p == 0 for row in rows)]
        dimension = 0
        while p ** dimension < len(solutions):
            dimension += 1
        assert p ** dimension == len(solutions)
        assert rank_mod_p(rows, p) == 3 - dimension
        kernel = kernel_vector_mod_p(rows, p)
        if dimension == 0:
            assert kernel is None
        else:
            assert tuple(kernel) in solutions and any(kernel)
            assert next(c for c in kernel if c) == 1
