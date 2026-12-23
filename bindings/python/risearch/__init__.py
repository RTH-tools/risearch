"""Python interface to RIsearch."""

from ._api import index, search
from ._native import TargetIndex

__all__ = [
    "TargetIndex",
    "index",
    "search",
]
