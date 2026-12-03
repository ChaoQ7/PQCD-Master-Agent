"""Bind original planning YAML, stored endpoints and library tensor definitions."""
from .planned_amplitude import load_stages


def build_from_plan(graphs):
    return load_stages(graphs)
