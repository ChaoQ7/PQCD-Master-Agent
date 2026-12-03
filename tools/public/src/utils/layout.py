"""Resolve project resources without changing immutable run snapshot paths.

Legacy logical resource names remain valid at this boundary; physical files
live exclusively under src, resources, and artifacts. Subdirectory roots
(e.g. a skill bundle) are resolved normally, never remapped.
"""
from pathlib import Path

GROUPS = {
    **dict.fromkeys(('core_architecture', 'pqcd_algebra_PY', 'pqcd_algebra_C', 'symbolic',
                     'numerical', 'validation', 'utils'), 'src'),
    **dict.fromkeys(('configs', 'input', 'rules', 'schemas', 'prompts',
                     'skills'), 'resources'),
    **dict.fromkeys(('runs', 'test', 'review', 'references'), 'artifacts'),
}


def project_path(root: Path, relative) -> Path:
    root, relative = Path(root), Path(relative)
    if relative.is_absolute():
        return relative
    if relative.parts and (root / 'resources').is_dir():
        group = GROUPS.get(relative.parts[0])
        if group == 'resources':
            return root / 'resources' / relative
    if (root / 'pyproject.toml').is_file() and (root / 'src').is_dir():
        group = GROUPS.get(relative.parts[0]) if relative.parts else None
        if group:
            return root / group / relative
    return root / relative
