"""Probe NonlinearProblem.solve API in dolfinx 0.11."""
import inspect
from dolfinx.fem.petsc import NonlinearProblem
print([m for m in dir(NonlinearProblem) if not m.startswith("_")])
print(inspect.signature(NonlinearProblem.solve))
