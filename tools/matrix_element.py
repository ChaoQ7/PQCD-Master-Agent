"""A matrix element has explicit coefficients and insertion convention, not a type switch."""
from copy import deepcopy


def declaration(plan):
    value=plan.get('task',{}).get('matrix_element')
    if value is None:
        raise ValueError('task.matrix_element is required: declare the matrix element, coefficient_policy and insertion_factor')
    if not isinstance(value,dict) or set(value)-{'definition','coefficient_policy','insertion_factor','kinematic_variables'}:
        raise ValueError('task.matrix_element accepts definition, coefficient_policy, insertion_factor and optional kinematic_variables')
    if not isinstance(value.get('definition'),str) or not value['definition'].strip():
        raise ValueError('Declare task.matrix_element.definition, including the states and inserted interaction')
    if value.get('coefficient_policy') not in ('library','unit'):
        raise ValueError('coefficient_policy must be library or unit; intrinsic operator factors are always retained')
    if value.get('insertion_factor') not in ('1','-I'):
        raise ValueError('insertion_factor must be 1 (matrix element) or -I (adopted amplitude insertion)')
    if not isinstance(value.get('kinematic_variables',{}),dict):
        raise ValueError('kinematic_variables must map independent variable names to definitions')
    return dict(deepcopy(value),declaration_source='explicit')


def first_difference(left, right):
    """Describe where two contract strings diverge, for actionable feedback."""
    for index, (a, b) in enumerate(zip(left, right)):
        if a != b:
            start = max(0, index - 20)
            return index + 1, left[start:index + 20], right[start:index + 20]
    if len(left) != len(right):
        index = min(len(left), len(right))
        return index + 1, left[max(0, index - 20):index + 20], right[max(0, index - 20):index + 20]
    return None


def validate_declarations(plan, strategy):
    """Static contract check: needs no library resolution.

    Runs before interaction resolution so a packaging or library failure cannot
    hide a planning-contract error."""
    from .strategy import definitions
    declared = declaration(plan)
    for entry in definitions(strategy) or []:
        text = entry.get('matrix_element')
        if text == declared['definition']:
            continue
        detail = first_difference(declared['definition'], text if isinstance(text, str) else '')
        hint = ''
        if detail is not None:
            position, left, right = detail
            hint = (' First difference at character ' + str(position) + ': plan ...' + left +
                    '... vs strategy ...' + right + '...')
        elif not isinstance(text, str):
            hint = ' Strategy matrix_element must be a string.'
        raise ValueError('Strategy matrix_element must match task.matrix_element.definition; '
                         'copy that string verbatim (explain the states in plan, not in the '
                         'decomposition).' + hint)
    return declared


def validate_interaction(plan,resolved,strategy):
    """Check requested declarations against library identities, without algebra."""
    from .strategy import definitions
    declared=declaration(plan)
    if resolved.get('schema')=='pqcd.resolved_interaction_components.v1':
        for component in resolved['components']:
            validate_interaction(plan,component['resolved'],strategy)
        return declared
    names=set(resolved['names']) | {t['record']['name'] for t in resolved['terms']}
    selected_definitions=definitions(strategy)
    if selected_definitions is not None:
        covered={row['interaction'] for row in selected_definitions}
        for term in resolved.get('terms',[]):
            owners={term['record']['name'],term.get('hamiltonian')}-{None}
            if not owners & covered:
                raise ValueError('Selected interaction term has no decomposition/extraction definition: '+term['record']['name']+
                    '; declare its actual coefficient map or remove that unrequested interaction explicitly')
    for entry in selected_definitions or []:
        if entry['interaction'] not in names:
            raise ValueError('Decomposition interaction is not selected in plan: '+entry['interaction'])
        if entry['matrix_element']!=declared['definition']:
            raise ValueError('Strategy matrix_element must match task.matrix_element.definition; a decomposition cannot change the inserted matrix element')
    return declared
