"""Public workflow names and bindings to the internal calculation modules."""

STAGE_IMPLEMENTATIONS = {
    "X-diagram": "generate_diagrams",
    "X-amplitude": "generate_amplitudes",
    "X-simplify": "simplify_amplitudes",
    "X-resummation": "apply_sudakov",
    "X-numerical": "numeric_evaluate",
}
STAGES = tuple(STAGE_IMPLEMENTATIONS)
_PUBLIC_NAMES = {implementation: name for name, implementation in STAGE_IMPLEMENTATIONS.items()}


def public_stage(name):
    return _PUBLIC_NAMES.get(name, name)


def stage_mapping(values):
    """Expose saved capability keys under the current tool names."""
    result = {public_stage(name): value for name, value in values.items()}
    # A current entry takes precedence if a record contains both spellings.
    result.update({name: value for name, value in values.items() if name not in _PUBLIC_NAMES})
    return result


def normalize_record(record):
    """Read historical run names without changing artifacts or saved files."""
    result = dict(record)
    if "required_stages" in record:
        result["required_stages"] = [public_stage(name) for name in record["required_stages"]]
    if "stages" in record:
        result["stages"] = [{**entry, "stage": public_stage(entry["stage"])} for entry in record["stages"]]
    for key in ("capabilities", "capability_reasons"):
        if key in record:
            result[key] = stage_mapping(record[key])
    if "preparation" in record:
        result["preparation"] = normalize_record(record["preparation"])
    return result
