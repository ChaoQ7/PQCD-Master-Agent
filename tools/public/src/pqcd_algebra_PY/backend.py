"""Context-local algebra selection; imported function bindings stay valid."""
from contextlib import contextmanager
from contextvars import ContextVar

_backend = ContextVar('pqcd_algebra_backend', default='helicity')


class _BackendChange(str):
    """Keep the previous-name string API, with a clear interactive display."""

    def __new__(cls, previous, current):
        result = super().__new__(cls, previous)
        result.current = current
        return result

    def __repr__(self):
        return f'切换前模式: {str(self)}; 切换后模式: {self.current}'

    def __getnewargs__(self):
        return str(self), self.current


def _validate(name):
    if name not in ('helicity', 'general'):
        raise ValueError('Algebra backend must be helicity or general')
    # A saved set_backend() result is a string subclass. Store only its name,
    # so get_backend() never inherits the old transition's display metadata.
    return str(name)


def GetBackend():
    return _backend.get()


def SetBackend(name):
    """Select a backend and return the previous name with a transition repr.

    The REPL shows both modes. The return value remains a previous-name string
    usable as SetBackend(saved). Scripts stay quiet unless explicitly printed
    with print(repr(SetBackend(name))).
    """
    previous = GetBackend()
    current = _validate(name)
    _backend.set(current)
    return _BackendChange(previous, current)


@contextmanager
def AlgebraBackend(name):
    """Temporarily select an engine, restoring it even after an exception."""
    token = _backend.set(_validate(name))
    try:
        yield
    finally:
        _backend.reset(token)
