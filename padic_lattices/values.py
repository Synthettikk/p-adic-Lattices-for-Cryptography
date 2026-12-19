"""Exact norm values.

An ultrametric norm ``N`` on a ``Q_p``-vector space takes its values in the
discrete set

    Gamma = c_1 p^Z  u ... u  c_s p^Z  u {0},

one copy of ``p^Z`` per commensurability class.  Choosing the representatives
so that ``1 <= c_1 < c_2 < ... < c_s < p``, every nonzero value is written
uniquely as ``c_i p^k`` and

    c_i p^k < c_j p^l   <=>   (k, i) < (l, j)   lexicographically.

A :class:`NormValue` stores the pair ``(k, i)`` only.  Comparisons,
commensurability tests and ``log_p`` of ratios are therefore exact integer
operations: the real numbers ``c_i`` are never needed by any algorithm.
"""

from __future__ import annotations

from functools import total_ordering


@total_ordering
class NormValue:
    """The value ``c_cls * p^exponent`` (or ``0``) of an ultrametric norm.

    ``cls`` is an integer label of the commensurability class; labels are
    ordered like the representatives of the classes in ``[1, p)``.
    """

    __slots__ = ("_k", "_cls")

    def __init__(self, exponent, cls=0):
        self._k = int(exponent)
        self._cls = int(cls)

    @classmethod
    def zero(cls):
        """The norm of the zero vector."""
        value = cls.__new__(cls)
        value._k = None
        value._cls = None
        return value

    # -- accessors -----------------------------------------------------------

    def is_zero(self) -> bool:
        return self._k is None

    @property
    def exponent(self) -> int:
        """``k`` such that the value is ``c_cls * p^k``."""
        self._require_nonzero()
        return self._k

    @property
    def cls(self) -> int:
        """Label of the commensurability class of the value."""
        self._require_nonzero()
        return self._cls

    def _require_nonzero(self):
        if self._k is None:
            raise ValueError("the zero norm value has no exponent or class")

    # -- order ---------------------------------------------------------------

    def _key(self):
        return (0,) if self._k is None else (1, self._k, self._cls)

    def __eq__(self, other):
        if not isinstance(other, NormValue):
            return NotImplemented
        return self._key() == other._key()

    def __lt__(self, other):
        if not isinstance(other, NormValue):
            return NotImplemented
        return self._key() < other._key()

    def __hash__(self):
        return hash(self._key())

    # -- arithmetic of the value group ---------------------------------------

    def scale(self, j: int) -> "NormValue":
        """The value multiplied by ``p^j`` (so ``N(p^j x) = N(x).scale(-j)``)."""
        if self._k is None:
            return self
        return NormValue(self._k + int(j), self._cls)

    def commensurable(self, other: "NormValue") -> bool:
        """Whether ``self / other`` lies in ``p^Z``."""
        if self._k is None or other._k is None:
            return False
        return self._cls == other._cls

    def log_ratio(self, other: "NormValue") -> int:
        """``log_p(self / other)`` for two commensurable values."""
        if not self.commensurable(other):
            raise ValueError("norm values are not commensurable")
        return self._k - other._k

    def ceil_log_ratio(self, other: "NormValue") -> int:
        """``ceil(log_p(self / other))`` for two nonzero values (exact)."""
        self._require_nonzero()
        other._require_nonzero()
        # self/other = (c_a/c_b) p^(k_a-k_b) with c_a/c_b in (1/p, p)
        return self._k - other._k + (1 if self._cls > other._cls else 0)

    def __repr__(self):
        if self._k is None:
            return "NormValue(0)"
        return f"NormValue(p^{self._k}, class {self._cls})"
