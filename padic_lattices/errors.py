"""Exceptions raised by :mod:`padic_lattices`."""


class InsufficientPrecisionError(ArithmeticError):
    """SageMath cannot carry out a computation at the working p-adic precision.

    This error relays SageMath's own ``PrecisionError``. Re-run the computation
    with a larger precision.
    """


class NormConstructionError(ValueError):
    """The data given to a norm constructor does not define a norm, or the
    commensurability classes of the weights could not be decided exactly."""


class SingularMatrixError(ArithmeticError):
    """A matrix that must be invertible is singular."""


class DescentLimitReached(RuntimeError):
    """A descent exceeded ``max_descents`` (the target probably lies in the
    span of the family, where the descent never stops)."""
