import pytest
from sage.all import QQ, RDF, RR, ZZ, Qp, Zp, matrix, vector

from padic_lattices.backend import (as_matrix, as_scalar, as_vector, columns,
                                    leading_digit, matrix_of_columns, p_power,
                                    valuation)

P = 5
K = Qp(P, 20)


def test_valuation_of_padic_numbers():
    assert valuation(K(25), P) == 2
    assert valuation(K(1) / 125, P) == -3
    assert valuation(K(0), P) is None
    a = K(1 + 5**3)
    assert valuation(a - K(1), P) == 3
    # zero at the working precision (SageMath's convention)
    assert valuation(a - a, P) is None


def test_valuation_of_exact_rationals():
    assert valuation(50, P) == 2
    assert valuation(QQ(3) / 25, P) == -2
    assert valuation(ZZ(0), P) is None


def test_valuation_over_another_prime():
    with pytest.raises(ValueError):
        valuation(Qp(3)(1), P)


def test_floating_point_numbers_are_rejected():
    with pytest.raises(TypeError):
        as_scalar(0.5)
    with pytest.raises(TypeError):
        valuation(RR(2), P)
    with pytest.raises(TypeError):
        as_vector([RDF(1), RDF(2)])
    with pytest.raises(TypeError):
        as_matrix([[0.5, 1], [2, 3]])


def test_leading_digit():
    x = K(3 * 5**2 + 4 * 5**3)
    assert leading_digit(x, 2, P) == 3
    assert leading_digit(x, 1, P) == 0  # the valuation is larger than 1
    with pytest.raises(ValueError):
        leading_digit(x, 3, P)  # the valuation is smaller than 3
    assert leading_digit(K(0), 0, P) == 0
    assert leading_digit(K(-1), 0, P) == 4  # -1 = 4 + 4*5 + 4*5^2 + ...
    assert leading_digit(QQ(7) / 5, -1, P) == 2  # 7/5 = 2/5 + 1


def test_p_power():
    assert p_power(K(1), P, -2) == K(1) / 25
    assert valuation(p_power(Zp(P, 20)(1), P, -1), P) == -1
    assert p_power(3, P, 2) == 25
    assert p_power(ZZ(1), P, -1) == QQ(1) / 5


def test_vectors_and_matrices():
    assert as_vector([1, 2, 3]).base_ring() == ZZ
    assert as_vector([1, 2, 3], K).base_ring() == K
    M = as_matrix([[1, 2], [3, 4]], K)
    assert M.base_ring() == K and M.nrows() == 2
    assert as_matrix(M) is M
    u, v = vector(K, [1, 0, 2]), vector(K, [3, 4, 5])
    B = matrix_of_columns([u, v])
    assert B.dimensions() == (3, 2)
    assert B.column(1) == v
    assert columns(B) == [u, v]
    assert columns([[1, 2], [3, 4]]) == [vector(ZZ, [1, 2]), vector(ZZ, [3, 4])]
