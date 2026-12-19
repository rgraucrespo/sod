"""Discover native SOD data for cluster expansion fitting."""

from .data import CEFitError, TrainingData, scan
from .features import FeatureBatch, evaluate_features, evaluate_model

__all__ = ["CEFitError", "TrainingData", "scan", "FeatureBatch", "evaluate_features", "evaluate_model", "crossval", "train"]


def crossval(*args, **kwargs):
    """Validate a CE with NumPy, using the compiled correlation batch."""
    from .workflow import crossval as run
    return run(*args, **kwargs)


def train(*args, **kwargs):
    """Fit a CE with NumPy and export a compiled-readable model."""
    from .workflow import train as run
    return run(*args, **kwargs)
