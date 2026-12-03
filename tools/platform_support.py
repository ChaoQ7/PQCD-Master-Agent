"""Compiler argument lists shared by checks and generated-program builds."""
import json
import os
from pathlib import Path
import shlex
import subprocess

def compiler_command(value=None):
    if value is None and os.environ.get('PQCD_CXX_JSON'):
        return _arguments(os.environ['PQCD_CXX_JSON'])
    value = value or os.environ.get('CXX', 'c++')
    if Path(value).is_file():
        return [value]
    if os.name == 'nt':
        # CXX may be one quoted absolute executable. Command+flags uses JSON.
        return [value.strip('"')]
    return shlex.split(value)

def _arguments(value):
    result = json.loads(value)
    if not isinstance(result, list) or not result or not all(isinstance(s, str) for s in result):
        raise ValueError('Compiler/linker configuration must be a nonempty JSON string list')
    return result

def gsl_flags():
    if os.environ.get('PQCD_GSL_FLAGS_JSON'):
        return _arguments(os.environ['PQCD_GSL_FLAGS_JSON'])
    result = subprocess.run(['pkg-config', '--cflags', '--libs', 'gsl'], capture_output=True, text=True, check=True)
    return shlex.split(result.stdout)

def executable_name(name):
    return name + '.exe' if os.name == 'nt' else name
