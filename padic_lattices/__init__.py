"""padic_lattices: exact algorithms on p-adic lattices (work in progress).

Norm values are exact (:class:`NormValue`); p-adic computations follow
SageMath's precision conventions.
"""

from .errors import (DescentLimitReached, InsufficientPrecisionError,
                     NormConstructionError, SingularMatrixError)
from .values import NormValue

__version__ = "0.1.0.dev0"

__all__ = [
    "DescentLimitReached",
    "InsufficientPrecisionError",
    "NormConstructionError",
    "NormValue",
    "SingularMatrixError",
]
