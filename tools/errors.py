"""Errors which cannot be repaired by rewriting a projection strategy."""


class UnsupportedProcessError(ValueError):
    """The requested process is outside the implemented backend scope."""


class MissingNumericalInputError(ValueError):
    """A physical parameter needs an explicit value or approximation."""
