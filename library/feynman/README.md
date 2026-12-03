# Feynman rules and CXZ format

This directory groups physics contracts with the LCDA library:

```text
standard_diagram.md            # three-part graph format
standard_diagram.schema.json   # single-document schema
template.cxz                   # single-graph starting template
```

`template.cxz` is a valid single-graph shape template. Replace the endpoint names,
`lcda` IDs, `rule_id` values and coupling values for the target task. It is not a
generic process specification; use a real `graph_process` input to generate graphs.

LCDA records remain in `../lcda/`.

Vertex/current/propagator formula definitions are built into `../../tools/feynman_rules.py`. No external JSON rule registry is used.

## Built-in formula coverage

`tools/feynman_rules.py:get_rules()` returns 20 indexed templates: qqg,
3g, 4g, quark/photon and lepton/photon, ghost/gluon; quark, gluon,
photon, lepton and ghost propagators; vector, axial, scalar, pseudoscalar,
tensor currents, meson/baryon projectors, and derivative/contact dipole spin tensors.
All vertex momenta are incoming. See the module conventions for Fourier,
charge, ghost and Hamiltonian-insertion signs. The four-gluon intermediate
adjoint index is local to each vertex.

`four_fermion_vertex(record, bindings)` compiles the ordered V±A four-fermion
records in the Hamiltonian library, retaining colors and coefficients once.
Bind penguin f explicitly for each flavor term. Dipoles are separately parsed by
`operator_vertices.py` from the frozen Hamiltonian expression, including the
nonabelian two-gluon contact. This does not parse arbitrary derivative operators. Electroweak W/Z/Higgs vertices, counterterms,
full NLO schemes and dimensional gamma5 are not included.

`tools/tensor_amplitude.py` constructs a finite indexed tensor sum from bound
rules; its evaluator contracts 4D spin/Lorentz and SU(3) color components.
`tools/planned_amplitude.py` binds stored four-quark/dipole CXZ graphs, a frozen
Hamiltonian record and LCDA projections to that common contraction engine.
`tools/symbolic_tensor.py` also reduces the existing matrix-output channels
through graph-derived Dirac cycles and exact fundamental Fierz contractions.
There are no fixed vertex counts or hand-written decay traces in the assembler.

New four-quark output is `momentum_space_tensor_amplitudes`: explicit factors,
index sums, Wick signs, coefficients, routing and projector definitions. It is
an executable raw amplitude representation, with no hard-kernel approximations.
The existing simplify/Fourier/numerical consumers have not yet been adapted to
this indexed representation. The graph enumerator inserts qqg, qqgamma, three-gluon and four-gluon
vertices at the specified total gs power. Elementary photons contribute an
external polarization, with no LCDA or convolution variables. Dipole derivatives
use the all-incoming Fourier convention; O8g includes its two-gluon contact.
Colour/Lorentz sums of the four-gluon rule remain paired in the raw tensor.
See the skill tool interface for supported orders and validation.
