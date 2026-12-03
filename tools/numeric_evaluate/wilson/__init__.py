"""One archived C++ implementation for exported programs and Python checks."""
from functools import lru_cache
from pathlib import Path
import ctypes
import hashlib
import json
import os
import re
import shlex
import shutil
import subprocess
import tempfile
from ...platform_support import compiler_command

ROOT = Path(__file__).resolve().parent
SCHEME = 'b2pik_lo_nf5_nf4'


def configuration(value=None):
    value = dict(value or {})
    if set(value) - {'scheme'} or value.get('scheme', SCHEME) != SCHEME:
        raise ValueError('Wilson running requires scheme: ' + SCHEME +
                         '; this archived profile has fixed matching and threshold inputs')
    return {'scheme': SCHEME}


def bindings(values, scale, plan, scalar):
    """Replace existing library coefficients; never introduce another weight."""
    if plan.get('task', {}).get('matrix_element', {}).get('coefficient_policy') != 'library':
        return {}, None
    options = plan.get('output', {}).get('numeric_parameters', {}) or {}
    fixed = options.get('symbols', {})
    symbols = set().union(*(v.free_symbols for v in values))
    selected = {s: int(str(s)[1:]) for s in symbols
                if re.fullmatch(r'C(?:[1-9]|10)', str(s)) and str(s) not in fixed}
    if not selected:
        return {}, None
    config = configuration(options.get('wilson'))
    return {s: scalar.Function('WilsonC')(scalar.Integer(i), scale)
            for s, i in selected.items()}, config


def provenance(directory=None):
    root = Path(directory) if directory else ROOT
    profile = json.loads((root / 'profile.json').read_text())
    profile['runtime_sha256'] = hashlib.sha256((root / 'running.hpp').read_bytes()).hexdigest()
    return profile


def export(directory, source=None):
    source = Path(source) if source else ROOT
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    for name in ('running.hpp', 'profile.json', 'README.md'):
        shutil.copy2(source / name, directory / name)


@lru_cache(maxsize=4)
def _compiled(header_text, compiler):
    # The reference checker calls exactly the header included by generated C++.
    # Keep compiler products outside the installed plugin; the handle owns them.
    directory = tempfile.TemporaryDirectory(prefix='pqcd_wilson_')
    root = Path(directory.name)
    (root / 'running.hpp').write_text(header_text)
    (root / 'bridge.cpp').write_text('''#include "running.hpp"
#include <cstddef>
#include <cstdio>
extern "C" int evaluate(double index, size_t n, const double* t, double* out,
                         char* error, size_t size) {
    try { for (size_t i=0;i<n;++i) out[i]=pqcd_wilson::WilsonC(index,t[i]); return 0; }
    catch (const std::exception& exc) { std::snprintf(error,size,"%s",exc.what()); return 1; }
}
''')
    library = root / ('reference.dll' if os.name == 'nt' else 'reference.so')
    command = (json.loads(compiler) if compiler.startswith('[') else compiler_command(compiler))
    result = subprocess.run([*command, '-std=c++17', '-O2', '-shared',
                             *([] if os.name == 'nt' else ['-fPIC']), str(root / 'bridge.cpp'), '-o', str(library)],
                            capture_output=True, text=True, timeout=90)
    if result.returncode:
        directory.cleanup()
        raise RuntimeError('Wilson reference compilation failed: ' + result.stderr[-3000:])
    # Python 3.8+ does not use PATH to resolve dependent DLLs for ctypes.
    dll_dirs = []
    if os.name == 'nt':
        for entry in os.environ.get('PATH', '').split(os.pathsep):
            if entry and Path(entry).is_dir():
                dll_dirs.append(os.add_dll_directory(entry))
    handle = ctypes.CDLL(str(library))
    handle._dll_directories = dll_dirs
    handle._temporary_directory = directory
    pointer = ctypes.POINTER(ctypes.c_double)
    handle.evaluate.argtypes = [ctypes.c_double, ctypes.c_size_t, pointer, pointer,
                                ctypes.c_char_p, ctypes.c_size_t]
    handle.evaluate.restype = ctypes.c_int
    if os.name == 'nt':
        # Windows cannot unlink a mapped DLL. Unload before TemporaryDirectory's
        # weakref exit cleanup runs; the cache keeps the library live meanwhile.
        import atexit
        def cleanup():
            import _ctypes
            _ctypes.FreeLibrary(handle._handle)
            handle._handle = 0
            directory.cleanup()
            for entry in dll_dirs:
                entry.close()
        atexit.register(cleanup)
    return handle


def evaluator(config, directory=None):
    configuration(config)
    root = Path(directory) if directory else ROOT

    def evaluate(index, scale):
        import numpy as np
        index = complex(index)
        if index.imag or not np.isfinite(index.real) or index.real != int(index.real) or not 1 <= index.real <= 10:
            raise ValueError('WilsonC requires an integer four-quark index 1...10')
        array = np.asarray(scale)
        if np.iscomplexobj(array) and np.any(array.imag != 0):
            raise ValueError('Wilson scale must be real')
        values = np.ascontiguousarray(array.real, dtype=np.float64)
        result = np.empty(values.size, dtype=np.float64)
        handle = _compiled((root / 'running.hpp').read_text(), json.dumps(compiler_command()))
        error = ctypes.create_string_buffer(2048)
        pointer = ctypes.POINTER(ctypes.c_double)
        status = handle.evaluate(index.real, values.size, values.ctypes.data_as(pointer),
                                 result.ctypes.data_as(pointer), error, len(error))
        if status:
            raise ValueError(error.value.decode())
        return result.reshape(array.shape)

    return evaluate
