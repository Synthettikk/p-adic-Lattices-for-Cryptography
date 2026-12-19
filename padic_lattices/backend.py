"""Scalars, vectors and matrices: small helpers on top of SageMath.

The algorithms of this package compute with SageMath p-adic numbers at a fixed
working precision (``Qp(p, prec)``, ``Zp(p, prec)``), and follow SageMath's
conventions: a p-adic number is zero when it is zero at the precision it is
known to (``x.is_zero()``). The results are correct as soon as the working
precision is large enough compared with the valuations involved.

Exact rationals (elements of ``ZZ`` or ``QQ``, or Python integers) are accepted
as inputs as well. Floating-point numbers are rejected.
"""

from __future__ import annotations

from contextlib import contextmanager

from sage.all import GF, QQ, ZZ, column_matrix, matrix, vector
from sage.rings.padics.padic_generic import pAdicGeneric
from sage.structure.element import Matrix, Vector

try:
    from sage.rings.padics.precision_error import PrecisionError
except ImportError:  # pragma: no cover - depends on the SageMath version

    class PrecisionError(Exception):
        """Placeholder, never raised, in case SageMath moves this exception."""


from .errors import InsufficientPrecisionError


# ---------------------------------------------------------------------------
# precision
# ---------------------------------------------------------------------------

@contextmanager
def certified(what):
    """Relay SageMath's ``PrecisionError`` as ``InsufficientPrecisionError``.

    SageMath raises ``PrecisionError`` when an operation cannot be carried out
    at the working precision. ``what`` names the computation, for the message.
    """
    try:
        yield
    except PrecisionError as error:
        raise InsufficientPrecisionError(
            f"{what}: the p-adic precision is too low ({error})"
        ) from error


# ---------------------------------------------------------------------------
# scalars
# ---------------------------------------------------------------------------

def is_padic_parent(parent) -> bool:
    """Whether ``parent`` is a SageMath p-adic ring or field."""
    return isinstance(parent, pAdicGeneric)


def is_padic(x) -> bool:
    """Whether ``x`` is a SageMath p-adic number."""
    parent = getattr(x, "parent", None)
    return callable(parent) and is_padic_parent(parent())


def _as_exact_rational(x):
    """``x`` as an element of ``ZZ`` or ``QQ``; anything else is refused."""
    if isinstance(x, bool):
        raise TypeError("booleans are not scalars")
    if isinstance(x, int):
        return ZZ(x)
    parent = getattr(x, "parent", None)
    if callable(parent) and parent() in (ZZ, QQ):
        return x
    raise TypeError(
        f"unsupported scalar {x!r} of type {type(x).__name__}: expected a "
        "SageMath p-adic number or an exact rational (floating-point numbers "
        "are not accepted)"
    )


def as_scalar(x):
    """Check a scalar: a p-adic number, or an exact rational.

    Python integers are converted to ``ZZ``; anything else raises ``TypeError``.
    """
    if is_padic(x):
        return x
    return _as_exact_rational(x)


def valuation(x, p):
    """The p-adic valuation of ``x``, or ``None`` when ``x`` is zero.

    A p-adic number is zero when it is zero at its precision (``x.is_zero()``),
    following SageMath's conventions.
    """
    x = as_scalar(x)
    if is_padic(x):
        prime = x.parent().prime()
        if prime != p:
            raise ValueError(f"p-adic number over the prime {prime}, expected {p}")
        if x.is_zero():
            return None
        return int(x.valuation())
    if x.is_zero():
        return None
    return int(x.valuation(p))


def leading_digit(x, k, p) -> int:
    """The residue of ``x * p^(-k)`` modulo ``p``, as an integer of ``[0, p)``.

    Requires ``v_p(x) >= k``; the result is ``0`` exactly when ``v_p(x) > k``
    or ``x`` is zero.
    """
    x = as_scalar(x)
    v = valuation(x, p)
    if v is None or v > k:
        return 0
    if v < k:
        raise ValueError(
            f"scalar of valuation {v} has no digit of weight {p}^{k} "
            "(valuation too small)"
        )
    if is_padic(x):
        with certified("leading digit"):
            return int(x.unit_part().residue())
    return int(GF(p)(x / ZZ(p) ** k))


def p_power(sample, p, k):
    """``p^k`` in the parent of the scalar ``sample``.

    For ``k < 0`` the result lives in the fraction field of that parent, so
    that ``p^k`` never becomes a floating-point number.
    """
    k = int(k)
    parent = getattr(sample, "parent", None)
    ring = parent() if callable(parent) else ZZ
    if k < 0:
        ring = ring.fraction_field()
    return ring(p) ** k


# ---------------------------------------------------------------------------
# vectors and matrices
# ---------------------------------------------------------------------------

def _check_base_ring(ring, what):
    """Refuse anything but p-adic numbers and exact rationals: in particular,
    vectors and matrices of floating-point numbers."""
    if is_padic_parent(ring) or ring in (ZZ, QQ):
        return
    raise TypeError(
        f"{what} over {ring}: expected SageMath p-adic numbers or exact "
        "rationals (floating-point numbers are not accepted)"
    )


def as_vector(v, ring=None):
    """A SageMath vector, from a vector or a sequence of scalars.

    With ``ring``, the entries are converted to ``ring``.
    """
    if isinstance(v, Vector):
        if ring is not None:
            v = v.change_ring(ring)
    else:
        v = vector(v) if ring is None else vector(ring, v)
    _check_base_ring(v.base_ring(), "vector")
    return v


def columns(B, ring=None):
    """The vectors of a family: the columns of a SageMath matrix, or the
    elements of a sequence of vectors."""
    if isinstance(B, Matrix):
        B = B.columns()
    return [as_vector(c, ring) for c in B]


def as_matrix(M, ring=None):
    """A SageMath matrix, from a matrix or a sequence of rows."""
    if isinstance(M, Matrix):
        if ring is not None:
            M = M.change_ring(ring)
    else:
        M = matrix(M) if ring is None else matrix(ring, M)
    _check_base_ring(M.base_ring(), "matrix")
    return M


def matrix_of_columns(vectors, ring=None):
    """The matrix whose columns are the given vectors (SageMath's
    ``column_matrix``)."""
    vectors = list(vectors)
    M = column_matrix(vectors) if ring is None else column_matrix(ring, vectors)
    _check_base_ring(M.base_ring(), "matrix")
    return M
