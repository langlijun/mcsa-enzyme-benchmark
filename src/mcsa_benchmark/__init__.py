"""A single API for 20 mechanism-informed case definitions."""
__version__ = "0.8.0"
from .evaluate import evaluate, evaluate_mechanism, evaluate_general, list_cases, load_case
__all__ = ["evaluate", "evaluate_mechanism", "evaluate_general", "list_cases", "load_case", "__version__"]
