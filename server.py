#!/usr/bin/env python3
"""PQCD stdio MCP server. The standalone agent supplies plans; this process never calls an LLM."""
from __future__ import annotations
import json
import sys
from typing import Literal

import bridge


if __name__ == "__main__" and "--doctor" in sys.argv:
    report = bridge.doctor()
    print(json.dumps(report, ensure_ascii=False, indent=2))
    sys.exit(0 if report["status"] == "ok" else 2)

from mcp.server.fastmcp import FastMCP

mcp = FastMCP("PQCD Master", log_level="WARNING", instructions="Confirm the physical initial and final states, including charge and particle/antiparticle identities, before selecting library states. Clarify missing observables, delivery scope and numerical kinematics. Examples and configuration values do not select the task. Use pqcd_context before planning. The standalone agent writes and reviews YAML; pqcd_prepare binds it deterministically. Ask for missing choices of engine (native C++ or sympy) and Dirac mode (general or helicity) before new standalone calculations. Reuse explicit choices from this request/current session only; past preferences and fixed subagent settings are not permanent standalone defaults. Pass both explicitly; preserve saved choices when continuing a run. Reuse a saved run's choices when continuing it. Diagram-only and read-only tasks do not require algebra choices. Use pqcd_algebra for standalone Python-driven mathematics and algebra without a decay plan; retain the five workflow tools: X-diagram, X-amplitude, X-simplify, X-resummation and X-numerical. Standalone algebra follows the same current-session choice rule, or inherits settings from its associated run. Select tools according to the user task and existing artifacts. Each computation tool owns only its stage; consume saved outputs without recomputing or auditing earlier physics. Retain input-format/integrity checks and checks of the current stage itself. Respect stage dependencies; complete amplitude or numerical form-factor calculations require all five stages. Partial and analytic tasks may stop at the requested artifact. No secondary model API or terminal input is used.")


@mcp.tool()
def pqcd_doctor() -> dict:
    """Check Python 3.10–3.14, scientific libraries, C++17/GSL and the writable data directory."""
    return bridge.doctor()


@mcp.tool()
def pqcd_context(states: list[str] | None = None, two_meson: bool = False) -> dict:
    """Get exact YAML templates, library names, selected CQ models, conventions and capabilities. Select states only after their physical charge and flavor identities are explicit; choose the matching charge-state records. Generic K/Kstar records are audit-only and rejected for new calculations. Do not invent library names."""
    return bridge.context(states, two_meson)


@mcp.tool()
def pqcd_validate(plan_yaml: str, strategy_yaml: str, task_contract: dict | None = None,
                  engine: Literal["native", "sympy"] = "native",
                  algebra_backend: Literal["general", "helicity"] = "general") -> dict:
    """Check the exact plan using the shared structure, frozen task, library, momenta, basis and topology gate. Creates no calculation run and performs no amplitudes or integration. A failed deterministic check cannot be overridden by AI review. Supply the task contract from the user's confirmed choices, not by copying the proposed plan."""
    return bridge.validate(plan_yaml,strategy_yaml,task_contract,engine,algebra_backend)


@mcp.tool()
def pqcd_prepare(plan_yaml: str, strategy_yaml: str, engine: Literal["native", "sympy"] = "native", analytic_only: bool = False, algebra_backend: Literal["general", "helicity"] = "helicity", task_contract: dict | None = None) -> dict:
    """Validate template YAML and save a run. Ask for missing engine and Dirac-mode choices unless already explicit in this request/current session; pass the selected values explicitly. Choices persist for later tools. API defaults preserve compatibility. Declare task.matrix_element coefficients and insertion factor independently of its optional basis decomposition. Use matrix_element_definitions/extraction_method with observables and output coefficients. Request output.items numerical_program for program generation only, or numerical_result for actual integration; never add integration to a code-only task. Set analytic_only for analytic tasks; it excludes numerical_result but permits numerical_program. No computation stages run yet."""
    return bridge.prepare(plan_yaml, strategy_yaml, engine, analytic_only, algebra_backend, task_contract=task_contract)


@mcp.tool(name="X-diagram")
def x_diagram(run_id: str) -> dict:
    """Step 1/5: generate Feynman diagrams using a prepared run's compiled input."""
    return bridge.step(run_id, "X-diagram")


@mcp.tool(name="X-amplitude")
def x_amplitude(run_id: str) -> dict:
    """Step 2/5: construct diagram amplitudes with the run's explicit native or sympy engine. Return Python and editable TeX. If the task stops here, the AI reviews and improves the TeX, compiles the final PDF and checks its layout before delivery."""
    return bridge.step(run_id, "X-amplitude")


@mcp.tool()
def pqcd_reduction(run_id: str) -> dict:
    """Read strategy.yaml pqcd_reduction and CXZ endpoints. enabled selects existing identical-PP reuse; optional exchange_topologies=true selects general LO single-gluon PP standard exchanges with destination physical LCDA/mass/model and weak/flavor rebinding. Report source/target pairs without contracting tensors or advancing stages. X-amplitude invokes and applies the same helper; later tools consume saved role bindings. This selected prescription is not an exact finite-x1 identity or a promise of agreement with P19."""
    return bridge.pqcd_reduction(run_id)


@mcp.tool(name="X-simplify")
def x_simplify(run_id: str) -> dict:
    """Step 3/5: consume the original plan.yaml and stage-two amplitudes.py; contract and simplify its saved tensors without reopening diagram or library files or auditing stage-two routing/connectivity checks. Return simplified amplitudes, open-chain matrices, LCDA_COMPONENTS and amplitudes.simplified.note.tex covering only this stage. Retain source/twist labels and zero rows with exact reconstruction checks of this stage's own LCDA decomposition. Physical-basis projection belongs to step four. If the task stops here, the AI reviews and improves the TeX, compiles the final PDF and checks its layout before delivery. TeX edits do not change calculation data."""
    return bridge.step(run_id, "X-simplify")


@mcp.tool()
def pqcd_algebra(code: str, engine: Literal['native', 'sympy'] | None = None,
                 algebra_backend: Literal['general', 'helicity'] | None = None,
                 run_id: str | None = None, timeout_seconds: int = 60) -> dict:
    """Run Python directly in the existing algebra program, independently of decay workflows. Use the explicitly selected engine and Dirac mode; ask for missing current-session choices, or inherit the associated run settings. Public algebra names (Factor, DiracTrace, etc.), A (algebra package), sp (selected scalar engine), ENGINE and WORKDIR are available. Print output or assign RESULT, including dictionaries/matrices. SymPy also supports Integrate, D and Solve; native uses its own supported API with no engine fallback. Optional run_id inherits saved choices and provides LoadAmplitudes(), returning verified PAYLOAD and OBJECTS. Save and return code, stdout and plain/LaTeX results. This does not advance any five-stage run."""
    return bridge.algebra(code, engine, algebra_backend, run_id, timeout_seconds)


@mcp.tool(name="X-resummation")
def x_resummation(run_id: str) -> dict:
    """Step 4/5: consume the saved simplified expressions and denominators directly, without regenerating amplitudes, traces or Wick signs or auditing earlier stages. Use the original strategy YAML for physical-basis projection, coefficient extraction and this stage's reconstruction checks; apply Fourier/Sudakov and assemble convolutions. Return sudakov.py and editable sudakov.note.tex covering the operations actually performed. If the task stops here, the AI reviews and improves the TeX, compiles the final PDF and checks its layout before delivery. All supported scalar/vector/tensor/open-matrix amplitudes use one coefficient solver and one per-graph/per-LCDA Fourier, evolution and convolution assembly. Saved coordinate adapters only bind producer conventions. Quadratic kernels use Bessel/Feynman-parameter formulas with impact delta constraints; other Fourier integrals remain explicit. The note follows the RDLambda second-note organization: final assembly, full weights, per-row numerators, kernels, scales, evolution, measures, zero rows and coherent totals. Stage five determines numerical compilation from the actual integrals, coordinates and numerical function definitions."""
    return bridge.step(run_id, "X-resummation")


@mcp.tool(name="X-numerical")
def x_numerical(run_id: str) -> dict:
    """Step 5/5: follow output.items in the original planning YAML. numerical_program generates the standard four-directory C++/GSL numerical program only, without compilation, point checks, integration or numeric.json. numerical_result generates, compiles, checks conversion and integrates, returning actual values and statistical errors. If both are requested, integrate. Do not turn a code-only request into an integration task. Real-order I/K/J/Y and Hankel functions support complex arguments through bundled AMOS/GSL, preserving explicit +/-i0 branches. Bessel arguments are compiled as complete expressions, including multiple radii, angular dependence and Cartesian distances. Virtuality/radius separation is optional and must be exact."""
    return bridge.step(run_id, "X-numerical")


@mcp.tool()
def pqcd_status(run_id: str) -> dict:
    """Read saved stage progress, errors, artifact paths and computed numerical observables."""
    return bridge.status(run_id)


if __name__ == "__main__":
    mcp.run(transport="stdio")
