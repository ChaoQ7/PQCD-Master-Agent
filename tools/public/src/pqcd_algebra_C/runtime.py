"""Disable SymEngine's optional Python symbolic conversion fallback.

The upstream extension dispatches arithmetic via its module-level _sympify.
Restrict that dispatcher for this process to native expressions and built-in
inputs. Unsupported operands return None for Python reverse arithmetic;
explicit scalar conversion raises instead of importing another engine.
No third-party files or binary extensions are edited.
"""
import symengine as se
from symengine.lib import symengine_wrapper as wrapper


def configure_native_conversion():
    if getattr(wrapper._sympify,'_cpqcd_native_only',False):
        return
    original=wrapper._sympify

    def native_only(value, raise_error=True):
        if isinstance(value,(se.Basic,se.MatrixBase,int,float,complex,str,list,tuple,dict)):
            return original(value,raise_error)
        if type(value).__module__=='pqcd_algebra_C.tensors':
            # Keep public tensor arithmetic in its own reverse operator so
            # scalar-left expressions retain component substitution metadata.
            if not raise_error:
                return None
            return original(value._symengine_(),raise_error)
        if raise_error:
            raise TypeError('Only native CPQCD scalars and built-in inputs are accepted; got '
                            +type(value).__module__+'.'+type(value).__name__)
        return None

    native_only._cpqcd_native_only=True
    wrapper._sympify=native_only
