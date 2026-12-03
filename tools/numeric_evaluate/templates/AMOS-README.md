# AMOS complex special functions

Vendored unmodified from SciPy v1.15.3, scipy/special/xsf/amos/amos.h.

Upstream: https://github.com/scipy/scipy/blob/v1.15.3/scipy/special/xsf/amos/amos.h
Download mirror: https://cdn.jsdelivr.net/gh/scipy/scipy@v1.15.3/scipy/special/xsf/amos/amos.h
SHA256: 2d55f6a99dd09e0a08aa0a0a697c3a5920a468b66cdf55f222762788bb8b5e69

The header contains the original Sandia/AMOS notice and the SciPy developers BSD 3-clause license. AMOS-LICENSE.txt additionally retains the SciPy project license.

The local Bessel.cpp wrapper uses GSL for real nonnegative arguments and AMOS for complex arguments, implements real negative-order reflection, and preserves the signed-zero side of the negative-real cut. The generated numerical program includes this header and needs only a C++17 compiler and GSL; no Python or Fortran runtime is required. Overflow, convergence and precision diagnostics are reported.
