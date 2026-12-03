"""The model sees the same generic field structure that the host validates."""
from copy import deepcopy
from pathlib import Path
import unittest

import yaml

from tools.plan_schema import (validate_schema,NUMERIC_SECTIONS,NUMERIC_OPTIONS,
    COORDINATES,CURRENT_TYPES,DECOMPOSITION_TYPES,EXTRACTION_METHODS,OUTPUT_ITEMS)
from tools.planning_tool_schema import tool_schemas

try:
    import jsonschema
except ImportError:
    jsonschema=None


ROOT=Path(__file__).resolve().parents[1]


def example():
    folder=ROOT/'examples/btok'
    return yaml.safe_load((folder/'plan.yaml').read_text()),yaml.safe_load((folder/'strategy.yaml').read_text())


class SchemaTreeTests(unittest.TestCase):
    def test_field_tree_has_required_numeric_location_and_closed_objects(self):
        schemas=tool_schemas();plan=schemas['plan'];props=plan['properties']
        self.assertEqual(set(plan['required']),{'task','interaction','kinematics','calculation','output'})
        self.assertFalse(plan['additionalProperties'])
        self.assertNotIn('numeric_parameters',props['calculation']['properties'])
        numeric=props['output']['properties']['numeric_parameters']
        self.assertEqual(set(numeric['properties']),NUMERIC_SECTIONS)
        for section,keys in NUMERIC_OPTIONS.items():
            self.assertEqual(set(numeric['properties'][section]['properties']),keys)
            self.assertFalse(numeric['properties'][section]['additionalProperties'])
        self.assertEqual(props['calculation']['properties']['gs_power']['type'],'integer')
        self.assertNotIn('const',props['calculation']['properties']['gs_power'])

    def test_representation_and_method_choices_share_runtime_constants(self):
        schemas=tool_schemas();strategy=schemas['strategy']['properties']
        definition=strategy['matrix_element_definitions']['anyOf'][1]['items']
        method=strategy['extraction_method']['anyOf'][1]['items']
        self.assertEqual(definition['properties']['current']['enum'],list(CURRENT_TYPES))
        self.assertEqual(definition['properties']['decomposition_type']['enum'],list(DECOMPOSITION_TYPES))
        self.assertEqual(method['properties']['method']['enum'],list(EXTRACTION_METHODS))
        self.assertEqual(schemas['plan']['properties']['kinematics']['properties']['coordinates']['enum'],list(COORDINATES))
        self.assertEqual(set(schemas['plan']['properties']['output']['properties']['items']['items']['enum']),OUTPUT_ITEMS)
        self.assertTrue({'current','basis','coefficients','observables'}<=set(definition['required']))

    def test_tool_schema_callers_cannot_mutate_later_requests(self):
        first=tool_schemas();first['plan']['properties']['calculation']['properties']['gs_power']['const']=2
        self.assertNotIn('const',tool_schemas()['plan']['properties']['calculation']['properties']['gs_power'])


@unittest.skipIf(jsonschema is None,'Optional jsonschema package is unavailable; field-tree tests still run')
class ToolSchemaBehaviorTests(unittest.TestCase):
    def assert_schema_valid(self,plan,strategy):
        schemas=tool_schemas()
        jsonschema.Draft202012Validator(schemas['plan']).validate(plan)
        jsonschema.Draft202012Validator(schemas['strategy']).validate(strategy)
        validate_schema(plan,strategy)

    def test_existing_generic_examples_pass_tool_and_runtime_structure(self):
        for path in (ROOT/'examples').glob('*/plan.yaml'):
            with self.subTest(example=path.parent.name):
                self.assert_schema_valid(yaml.safe_load(path.read_text()),yaml.safe_load((path.parent/'strategy.yaml').read_text()))

    def test_schema_documents_are_valid_json_schema(self):
        for schema in tool_schemas().values():jsonschema.Draft202012Validator.check_schema(schema)

    def test_misplaced_numeric_parameters_is_rejected_by_both_paths(self):
        plan,strategy=example();plan['calculation']['numeric_parameters']=plan['output'].pop('numeric_parameters')
        with self.assertRaises(jsonschema.ValidationError):jsonschema.validate(plan,tool_schemas()['plan'])
        with self.assertRaisesRegex(ValueError,'numeric_parameters belongs at plan.output'):validate_schema(plan,strategy)

    def test_invalid_representation_and_method_are_rejected_by_both_paths(self):
        for key,value in [('current','lorentz'),('method','guess_and_fit')]:
            plan,strategy=example()
            target=strategy['matrix_element_definitions'][0] if key=='current' else strategy['extraction_method'][0]
            target[key]=value
            with self.subTest(field=key):
                with self.assertRaises(jsonschema.ValidationError):jsonschema.validate(strategy,tool_schemas()['strategy'])
                with self.assertRaises(ValueError):validate_schema(plan,strategy)

    def test_runtime_and_tool_schema_do_not_force_all_processes_to_gs_squared(self):
        for power in [0,1,2,4,6]:
            plan,strategy=example();plan['calculation']['gs_power']=power
            self.assert_schema_valid(plan,strategy)
        plan['calculation']['gs_power']=True
        with self.assertRaises(jsonschema.ValidationError):jsonschema.validate(plan,tool_schemas()['plan'])
        with self.assertRaises(ValueError):validate_schema(plan,strategy)

    def test_arbitrary_symbol_names_and_explicit_constraints_remain_available(self):
        plan,strategy=example()
        plan['output']['numeric_parameters']['symbols']['my_scale']=1.25
        plan['kinematics']['constraints']={'mass_squared':{'initial':'m**2','p_prime':0},'q2':0}
        strategy['extraction_method'][0]['substitutions']={'SP(p,p)':'m**2'}
        self.assert_schema_valid(plan,strategy)

    def test_expression_strings_and_lowercase_coefficients_match_runtime(self):
        for field,value in [('basis',[1,'p_prime']),('coefficients',['A','b']),('observables',{'Fplus':1})]:
            plan,strategy=example();strategy['matrix_element_definitions'][0][field]=value
            with self.subTest(field=field):
                with self.assertRaises(jsonschema.ValidationError):jsonschema.validate(strategy,tool_schemas()['strategy'])
                with self.assertRaises(ValueError):validate_schema(plan,strategy)


if __name__=='__main__':unittest.main()
