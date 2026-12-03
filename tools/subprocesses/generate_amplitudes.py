#!/usr/bin/env python3
"""Subprocess entry: generate momentum-space amplitudes."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(HERE.parent / "public" / "src"))

from tools.generate_amplitudes.engine import main

if __name__ == "__main__":
    raise SystemExit(main())
