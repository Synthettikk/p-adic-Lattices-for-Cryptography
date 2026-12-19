"""Linear algebra over p-adic numbers and over F_p, delegated to SageMath.

* :func:`inverse` is SageMath's ``M.inverse()``;
* :func:`invariant_valuations` relies on SageMath's Smith normal form over
  ``Z_p``, which keeps track of the p-adic precision;
* :func:`rank_mod_p` and :func:`kernel_vector_mod_p` work over ``GF(p)``.

Matrices are SageMath matrices; sequences of rows are accepted and converted.
Exact matrices (over ``ZZ`` or ``QQ``) are accepted too and handled exactly.
As everywhere in this package, a p-adic number is zero when it is zero at its
precision (SageMath's convention).
"""

from __future__ import annotations

from sage.all import GF, QQ, ZZ, Infinity, matrix
from sage.structure.element import Matrix

from .backend import as_matrix, certified, is_padic_parent, valuation
from .errors import SingularMatrixError


def _scale_exponent(a, p):
    """The valuation of ``a``; for a zero, its absolute precision (``None``
    for an exact zero)."""
    v = valuation(a, p)
    if v is not None:
        return v
    precision = a.precision_absolute()
    return None if precision == Infinity else int(precision)


def _integral_form(M):
    """Write a p-adic matrix as ``M = p^k * Mz`` with ``Mz`` over ``Z_p``.

    Returns ``(k, Mz)``. ``k`` is the smallest valuation of the entries (the
    absolute precision is used for the zero entries, so that they convert to
    ``Z_p`` as well), and ``0`` for an exact zero matrix.
    """
    R = M.base_ring()
    p = R.prime()
    exponents = [_scale_exponent(a, p) for a in M.list()]
    k = min((v for v in exponents if v is not None), default=0)
    K = R.fraction_field()
    Mz = (M.change_ring(K) * K(p) ** (-k)).change_ring(K.integer_ring())
    return k, Mz


def inverse(M):
    """The inverse of a square matrix: SageMath's ``M.inverse()``.

    For p-adic matrices, ``M.inverse()`` keeps the same precision as a
    Gauss-Jordan elimination with pivots of minimal valuation (checked on
    random matrices when this module was written). Raises
    :class:`SingularMatrixError` if the matrix is singular (at the working
    precision, for a p-adic matrix).
    """
    M = as_matrix(M)
    if M.nrows() != M.ncols():
        raise ValueError("the matrix is not square")
    try:
        with certified("matrix inverse"):
            return M.inverse()
    except ZeroDivisionError:
        raise SingularMatrixError("the matrix is singular") from None


def invariant_valuations(M, p):
    """Valuations of the elementary divisors of ``M`` over ``Z_p``.

    ``M`` is any rectangular matrix. The returned list is nondecreasing and has
    length ``rank(M)`` (the rank at the working precision, for a p-adic matrix);
    its sum is the smallest valuation of the minors of size ``rank(M)``.
    """
    M = as_matrix(M)
    R = M.base_ring()
    if not is_padic_parent(R):
        return _exact_invariant_valuations(M, p)
    if R.prime() != p:
        raise ValueError(f"matrix over the {R.prime()}-adic numbers, expected p = {p}")
    k, Mz = _integral_form(M)
    # exact=False: the elementary divisors come at the working precision, so
    # that those which are zero at this precision (a smaller rank) are returned
    # instead of making SageMath raise a PrecisionError.
    with certified("Smith normal form"):
        D = Mz.smith_form(transformation=False, exact=False)
    result = []
    for i in range(min(D.nrows(), D.ncols())):
        v = valuation(D[i, i], p)
        if v is not None:
            result.append(v + k)
    return sorted(result)


def _exact_invariant_valuations(M, p):
    """:func:`invariant_valuations` for a matrix over ``ZZ`` or ``QQ``."""
    M = M.change_ring(QQ)
    denominator = M.denominator()
    divisors = (M * denominator).change_ring(ZZ).elementary_divisors()
    shift = ZZ(denominator).valuation(p)
    return sorted(int(d.valuation(p)) - shift for d in divisors if d != 0)


# ---------------------------------------------------------------------------
# linear algebra over F_p
# ---------------------------------------------------------------------------

def _matrix_mod_p(M, p, ncols):
    """``M`` over ``GF(p)``; SageMath reduces the integer entries modulo ``p``.

    ``ncols`` is only needed for a list without rows, whose number of columns
    SageMath cannot guess.
    """
    if isinstance(M, Matrix):
        return M.change_ring(GF(p))
    if len(M) == 0:
        if ncols is None:
            raise ValueError("ncols is needed for a matrix without rows")
        return matrix(GF(p), 0, ncols)
    return matrix(GF(p), M)


def rank_mod_p(M, p, ncols=None) -> int:
    """Rank over ``GF(p)`` of a matrix of integers.

    ``ncols`` is only needed when ``M`` is a list without rows.
    """
    return _matrix_mod_p(M, p, ncols).rank()


def kernel_vector_mod_p(M, p, ncols=None):
    """A nonzero vector of the right kernel over ``GF(p)``, or ``None``.

    The vector is a list of integers of ``[0, p)`` whose first nonzero entry is
    ``1`` (it is the first vector of the echelon basis of the kernel).
    """
    basis = _matrix_mod_p(M, p, ncols).right_kernel().basis()
    if not basis:
        return None
    return [int(a) for a in basis[0]]
