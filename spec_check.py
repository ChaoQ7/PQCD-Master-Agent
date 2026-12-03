"""Standalone adapter to the planning rules shared with the plugin runtime.

There is no second implementation of fractions, momenta or basis checks here.
The same report gates drafts, plugin preparation and standalone preparation.
"""
import yaml


def run(plan_yaml, strategy_yaml, library=None, settings=None, task_contract=None):
    from tools.planning_validation import inspect_plan
    try:
        plan = yaml.safe_load(plan_yaml) if isinstance(plan_yaml, str) else plan_yaml
        strategy = yaml.safe_load(strategy_yaml) if isinstance(strategy_yaml, str) else strategy_yaml
        result = inspect_plan(plan, strategy, task_contract=task_contract,
                              library=library, diagram_dry_run=True)
    except (ValueError, TypeError, KeyError, yaml.YAMLError) as error:
        result = {'status':'fail','checks':[{'kind':'plan.input','status':'fail',
                  'location':'plan/strategy','detail':str(error)}]}
    counts = {}
    for item in result.get('checks',[]):
        counts[item['status']] = counts.get(item['status'],0)+1
    return {**result, 'counts':counts,'settings':settings or {}}
