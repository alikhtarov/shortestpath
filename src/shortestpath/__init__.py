"""Uncertified numerical prototype; see the paper for the proposed exact algorithm."""
from .sparse import NumericalDegeneracyError, solve

__all__ = ["solve", "NumericalDegeneracyError"]
__version__ = "0.1.0"
