"""Retired compiled-qqbar entry point; production uses the five stage tools."""


class ProcessCalculation:
    def __init__(self, *args, **kwargs):
        raise ValueError('Compiled qqbar process inputs are retired; prepare the original planning YAML and use the generic endpoint tensor stages')


def calculate(*args, **kwargs):
    return ProcessCalculation(*args, **kwargs)
